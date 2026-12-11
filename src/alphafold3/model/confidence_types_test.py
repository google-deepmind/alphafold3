# Copyright 2024 DeepMind Technologies Limited
#
# AlphaFold 3 source code is licensed under the Apache License, Version 2.0
# (the "License"); you may not use this file except in compliance with the
# License. You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# To request access to the AlphaFold 3 model parameters, follow the process set
# out at https://github.com/google-deepmind/alphafold3. You may only use these
# if received directly from Google. Use is subject to terms of use available at
# https://github.com/google-deepmind/alphafold3/blob/main/WEIGHTS_TERMS_OF_USE.md

import re

from absl.testing import absltest
from absl.testing import parameterized
from alphafold3 import structure
from alphafold3.model import confidence_types
from alphafold3.model import model
from alphafold3.structure import mmcif
import numpy as np

ConfidenceCategory = confidence_types.ConfidenceCategory


def _get_test_structure() -> structure.Structure:
  return structure.from_atom_arrays(
      res_name=np.array(
          ['A'] * 3 + ['R'] * 2 + ['N'] * 4 + ['R'] * 2 + ['N'] * 2 + ['D'] * 3,
          dtype=object,
      ),
      res_id=np.array(
          [1, 1, 1, 2, 2, 3, 3, 3, 3, 1, 1, 2, 2, 3, 3, 3], dtype=np.int32
      ),
      chain_id=np.array(9 * ['A'] + 7 * ['B'], dtype=object),
      chain_type=np.array(16 * ['polypeptide(L)'], dtype=object),
      atom_b_factor=np.array(
          [70, 80, 90, 10, 30, 50, 50, 50, 50] + 7 * [95], dtype=np.float32
      ),
  )


class AtomConfidenceTest(parameterized.TestCase):

  def setUp(self):
    super().setUp()

    self.inference_result = model.InferenceResult(
        predicted_structure=_get_test_structure(),
    )

  def test_instantiation_ok(self):
    confidence_types.AtomConfidence(
        chain_id=['A', 'A'],
        atom_number=[0, 1],
        confidence=[80.0, 60.0],
        confidence_category=[ConfidenceCategory.MEDIUM, ConfidenceCategory.LOW],
    )

  def test_instantiation_error(self):
    with self.assertRaises(ValueError):
      confidence_types.AtomConfidence(
          chain_id=['A', 'A'],
          atom_number=[0, 1, 2],
          confidence=[80.0, 60.0],
          confidence_category=[ConfidenceCategory.MEDIUM],
      )

  def test_from_inference_result_ok(self):
    confidence_1d = confidence_types.AtomConfidence.from_inference_result(
        self.inference_result
    )

    with self.subTest('confidence_type'):
      self.assertIsInstance(confidence_1d.confidence[0], float)
      self.assertIsInstance(confidence_1d.confidence[1], float)
      self.assertIsInstance(confidence_1d.confidence[2], float)

    with self.subTest('confidence_value'):
      self.assertAlmostEqual(confidence_1d.confidence[0], 70.0)
      self.assertAlmostEqual(confidence_1d.confidence[3], 10.0)
      self.assertAlmostEqual(confidence_1d.confidence[6], 50.0)

    with self.subTest('confidence_category'):
      self.assertEqual(
          confidence_1d.confidence_category[0],
          ConfidenceCategory.MEDIUM,
      )
      self.assertEqual(
          confidence_1d.confidence_category[3],
          ConfidenceCategory.DISORDERED,
      )
      self.assertEqual(
          confidence_1d.confidence_category[6],
          ConfidenceCategory.LOW,
      )
      self.assertEqual(
          confidence_1d.confidence_category[10],
          ConfidenceCategory.HIGH,
      )

  def test_serialization_ok(self):
    confidence_1d = confidence_types.AtomConfidence.from_inference_result(
        self.inference_result
    )
    as_json = confidence_1d.to_json()
    from_json = confidence_types.AtomConfidence.from_json(as_json)
    self.assertIsInstance(as_json, str)
    self.assertEqual(from_json, confidence_1d)


class StructureConfidenceSummaryTest(parameterized.TestCase):

  def test_from_inference_result_ok(self):
    metadata = {
        'ptm': 0.613,
        'iptm': 0.432,
        'ranking_score': 0.789,
        'fraction_disordered': 0.123,
        'has_clash': True,
        'chain_pair_pae_min': np.array([[0.0, 0.2], [0.1, 0.0]]),
        'chain_pair_iptm': np.array([[0.6, 0.3], [0.2, 0.5]]),
        'iptm_ichain': np.array([0.9, 0.8]),
        'iptm_xchain': np.array([0.6, 0.5]),
        'token_chain_ids': ['A', 'B'],
    }
    inference_result = model.InferenceResult(
        metadata=metadata,  # pyrefly: ignore[bad-argument-type]
        predicted_structure=_get_test_structure(),
    )
    structure_confidence = (
        confidence_types.StructureConfidenceSummary.from_inference_result(
            inference_result
        )
    )
    np.testing.assert_array_equal(structure_confidence.ptm, 0.613)
    np.testing.assert_array_equal(structure_confidence.iptm, 0.432)
    np.testing.assert_array_equal(structure_confidence.ranking_score, 0.789)
    np.testing.assert_array_equal(
        structure_confidence.fraction_disordered, 0.123
    )
    np.testing.assert_array_equal(structure_confidence.has_clash, 1.0)
    np.testing.assert_array_equal(
        structure_confidence.chain_pair_pae_min,
        [[0.0, 0.2], [0.1, 0.0]],
    )
    np.testing.assert_array_equal(
        structure_confidence.chain_pair_iptm,
        [[0.6, 0.3], [0.2, 0.5]],
    )
    np.testing.assert_array_equal(structure_confidence.chain_ptm, [0.9, 0.8])
    np.testing.assert_array_equal(structure_confidence.chain_iptm, [0.6, 0.5])
    self.assertEqual(structure_confidence.chain_ids, ['A', 'B'])

  @parameterized.named_parameters(
      ('float32', np.float32), ('float64', np.float64)
  )
  def test_serialization_format(self, dtype):
    structure_confidence = confidence_types.StructureConfidenceSummary(
        ptm=0.612,
        iptm=0.432,
        ranking_score=0.789,
        fraction_disordered=0.0,
        has_clash=0.0,
        chain_pair_pae_min=np.array([[0.0, 0.2], [0.1, 0.0]], dtype=dtype),
        chain_pair_iptm=np.array([[0.6, 0.3], [0.2, 0.5]], dtype=dtype),
        chain_ptm=np.array([0.8, 0.9], dtype=dtype),
        chain_iptm=np.array([0.6, 0.5], dtype=dtype),
    )
    as_json = structure_confidence.to_json()
    # Check that all floats in json string have at most 2 decimal digit.
    regex_all_floats = r'\d+\.?\d*'
    regex_floats_with_3_decimals_or_more = r'\d+\.?\d\d\d+'
    self.assertLen(re.findall(regex_all_floats, as_json), 17)
    self.assertEmpty(re.findall(regex_floats_with_3_decimals_or_more, as_json))

  def test_serialization_ok(self):
    structure_confidence = confidence_types.StructureConfidenceSummary(
        ptm=0.612,
        iptm=0.432,
        ranking_score=0.789,
        fraction_disordered=0.0,
        has_clash=0.0,
        chain_pair_pae_min=np.array([[0.0, 0.2], [0.1, 0.0]]),
        chain_pair_iptm=np.array([[0.6, 0.3], [0.2, 0.5]]),
        chain_ptm=np.array([0.8, 0.9]),
        chain_iptm=np.array([0.6, 0.5]),
    )
    as_json = structure_confidence.to_json()
    from_json = confidence_types.StructureConfidenceSummary.from_json(as_json)
    self.assertIsInstance(as_json, str)
    # Check equality up to 2 decimal, which is how much we round values when
    # serializing to json.
    np.testing.assert_array_almost_equal(
        from_json.ptm,
        structure_confidence.ptm,
        decimal=2,
    )
    np.testing.assert_array_almost_equal(
        from_json.iptm,
        structure_confidence.iptm,
        decimal=2,
    )
    np.testing.assert_array_almost_equal(
        from_json.ranking_score,
        structure_confidence.ranking_score,
        decimal=2,
    )


class StructureConfidenceFullTest(parameterized.TestCase):

  def test_from_inference_result_ok(self):
    metadata = {
        'ptm': 0.613,
        'iptm': 0.432,
        'ranking_score': 0.789,
        'fraction_disordered': 0.0,
        'has_clash': 0.0,
        'token_chain_ids': ['A', 'A', 'B', 'B', 'C', 'D'],
        'token_res_ids': [1, 2, 1, 2, 1, 1],
    }
    numerical_data = {
        'full_pae': np.zeros((6, 6)),
        'contact_probs': np.zeros((6, 6)),
    }
    inference_result = model.InferenceResult(
        metadata=metadata,  # pyrefly: ignore[bad-argument-type]
        numerical_data=numerical_data,
        predicted_structure=_get_test_structure(),
    )
    structure_confidence = (
        confidence_types.StructureConfidenceFull.from_inference_result(
            inference_result
        )
    )
    self.assertLen(structure_confidence.pae, 6)
    self.assertLen(structure_confidence.pae[0], 6)
    self.assertLen(structure_confidence.contact_probs, 6)
    self.assertLen(structure_confidence.contact_probs[0], 6)
    np.testing.assert_array_equal(
        structure_confidence.atom_plddts,
        [70, 80, 90, 10, 30, 50, 50, 50, 50, 95, 95, 95, 95, 95, 95, 95],
    )
    np.testing.assert_array_equal(
        structure_confidence.atom_chain_ids, ['A'] * 9 + ['B'] * 7
    )
    np.testing.assert_array_equal(
        structure_confidence.token_chain_ids, ['A', 'A', 'B', 'B', 'C', 'D']
    )
    np.testing.assert_array_equal(
        structure_confidence.token_res_ids, [1, 2, 1, 2, 1, 1]
    )

  @parameterized.named_parameters(
      ('float32', np.float32), ('float64', np.float64)
  )
  def test_serialization_format(self, dtype):
    structure_confidence = confidence_types.StructureConfidenceFull(
        pae=np.array([[0.123, 0.456], [0.78901, 0.0]], dtype),
        token_chain_ids=['A', 'B'],
        token_res_ids=[1, 1],
        atom_plddts=[0.432, 0.4321],
        atom_chain_ids=['A', 'B'],
        contact_probs=np.array([[0.01111, 0.2222], [0.00333, 0.4]], dtype),
    )
    as_json = structure_confidence.to_json()
    # Check that all floats in json string have at most 2 decimal digits.
    regex_all_floats = r'\d+\.?\d*'
    regex_floats_with_3_decimals_or_more = r'\d+\.?\d\d\d+'
    self.assertLen(re.findall(regex_all_floats, as_json), 12)
    self.assertEmpty(re.findall(regex_floats_with_3_decimals_or_more, as_json))

  def test_serialization_ok(self):
    structure_confidence = confidence_types.StructureConfidenceFull(
        atom_chain_ids=['A', 'B'],
        atom_plddts=[0.432, 0.4321],
        contact_probs=np.array([[0.01111, 0.2222], [0.00333, 0.4]]),
        pae=np.array([[0.123, 0.456], [0.78901, 0.0]]),
        token_chain_ids=['A', 'B'],
        token_res_ids=[1, 1],
    )
    as_json = structure_confidence.to_json()
    from_json = confidence_types.StructureConfidenceFull.from_json(as_json)
    self.assertIsInstance(as_json, str)
    np.testing.assert_array_almost_equal(
        from_json.pae,
        structure_confidence.pae,
        decimal=1,
    )
    np.testing.assert_array_equal(
        from_json.token_chain_ids,
        structure_confidence.token_chain_ids,
    )
    np.testing.assert_array_equal(
        from_json.token_res_ids,
        structure_confidence.token_res_ids,
    )
    np.testing.assert_array_almost_equal(
        from_json.contact_probs,
        structure_confidence.contact_probs,
        decimal=2,
    )
    np.testing.assert_array_almost_equal(
        from_json.atom_plddts,
        structure_confidence.atom_plddts,
        decimal=2,
    )
    np.testing.assert_array_equal(
        from_json.atom_chain_ids,
        structure_confidence.atom_chain_ids,
    )

  def test_serialization_nan(self):
    structure_confidence = confidence_types.StructureConfidenceFull(
        pae=np.array([[0.123, 0.456], [0.78901, float('NaN')]]),
        token_chain_ids=['A', 'B'],
        token_res_ids=[1, 1],
        atom_plddts=[0.432, float('nan')],
        atom_chain_ids=['A', 'B'],
        contact_probs=np.array([[0.01111, 0.2222], [0.00333, 0.4]]),
    )
    json = structure_confidence.to_json()
    self.assertNotIn('nan', json)
    self.assertNotIn('NaN', json)
    self.assertIn('null', json)

  def test_serialization_atom_plddts_rounding_matches_mmcif(self):
    # Includes the float32 value from issue #779 (95.72499847f * 100.0f rounds
    # to 9572.5f in float32), its next representable float32 above the midpoint,
    # exact half-way ties (round-half-to-even), and range boundaries.
    below_mid = np.float32(95.72499847)
    above_mid = np.nextafter(below_mid, np.float32(100.0))
    b_factors = np.array(
        [
            0.0,
            0.004999999888241291,
            0.125,
            0.375,
            0.625,
            95.125,
            95.375,
            95.625,
            below_mid,
            above_mid,
            99.98499,
            99.98501,
            99.99,
        ],
        dtype=np.float32,
    )
    num_atoms = len(b_factors)
    struc = structure.from_atom_arrays(
        res_name=np.array(['ALA'] * num_atoms, dtype=object),
        res_id=np.arange(1, num_atoms + 1, dtype=np.int32),
        chain_id=np.array(['A'] * num_atoms, dtype=object),
        chain_type=np.array(['polypeptide(L)'] * num_atoms, dtype=object),
        atom_name=np.array(['CA'] * num_atoms, dtype=object),
        atom_element=np.array(['C'] * num_atoms, dtype=object),
        atom_b_factor=b_factors,
    )
    inference_result = model.InferenceResult(
        metadata={
            'token_chain_ids': ['A'],
            'token_res_ids': [1],
        },  # pyrefly: ignore[bad-argument-type]
        numerical_data={
            'full_pae': np.zeros((1, 1), dtype=np.float32),
            'contact_probs': np.zeros((1, 1), dtype=np.float32),
        },
        predicted_structure=struc,
    )
    full_conf = confidence_types.StructureConfidenceFull.from_inference_result(
        inference_result
    )
    from_json = confidence_types.StructureConfidenceFull.from_json(
        full_conf.to_json()
    )
    mmcif_plddts = [
        float(v) for v in struc.to_mmcif_dict()['_atom_site.B_iso_or_equiv']
    ]
    expected = [
        0.0,
        0.0,
        0.12,
        0.38,
        0.62,
        95.12,
        95.38,
        95.62,
        95.72,
        95.73,
        99.98,
        99.99,
        99.99,
    ]
    self.assertEqual(mmcif_plddts, expected)
    self.assertEqual(from_json.atom_plddts, mmcif_plddts)

  def test_serialization_clamping_and_special_values(self):
    structure_confidence = confidence_types.StructureConfidenceFull(
        pae=np.array([[-1.0, -0.0, 99.9, 100.0]], dtype=np.float32),
        token_chain_ids=['A'],
        token_res_ids=[1],
        atom_plddts=[-1.0, -0.0, 100.0, float('inf'), float('-inf')],
        atom_chain_ids=['A'] * 5,
        contact_probs=np.array([[-0.5, -0.0, 1.0, 1.5]], dtype=np.float32),
    )
    from_json = confidence_types.StructureConfidenceFull.from_json(
        structure_confidence.to_json()
    )
    self.assertEqual(from_json.atom_plddts, [0.0, 0.0, 99.99, 99.99, 0.0])
    self.assertEqual(from_json.contact_probs, [[0.0, 0.0, 1.0, 1.0]])
    self.assertEqual(from_json.pae, [[0.0, 0.0, 99.9, 99.9]])

  def test_serialization_contact_probs_and_pae_rounding(self):
    contact_probs = np.array(
        [[
            0.004999999888241291,
            0.014999999664723873,
            0.125,
            0.375,
            0.625,
            0.875,
        ]],
        dtype=np.float32,
    )
    pae = np.array(
        [[
            0.25,
            0.3499999940395355,
            0.44999998807907104,
            0.75,
            95.25,
            95.75,
        ]],
        dtype=np.float32,
    )
    structure_confidence = confidence_types.StructureConfidenceFull(
        pae=pae,
        token_chain_ids=['A'],
        token_res_ids=[1],
        atom_plddts=[0.0],
        atom_chain_ids=['A'],
        contact_probs=contact_probs,
    )
    from_json = confidence_types.StructureConfidenceFull.from_json(
        structure_confidence.to_json()
    )
    expected_contact_probs = [
        float(v)
        for v in mmcif.format_float_array(
            contact_probs.ravel(), num_decimal_places=2
        )
    ]
    expected_pae = [
        float(v)
        for v in mmcif.format_float_array(pae.ravel(), num_decimal_places=1)
    ]
    with self.subTest('contact_probs'):
      self.assertEqual(
          expected_contact_probs, [0.0, 0.01, 0.12, 0.38, 0.62, 0.88]
      )
      self.assertEqual(from_json.contact_probs, [expected_contact_probs])
    with self.subTest('pae'):
      self.assertEqual(expected_pae, [0.2, 0.3, 0.4, 0.8, 95.2, 95.8])
      self.assertEqual(from_json.pae, [expected_pae])


class ConfidenceCategoryTest(parameterized.TestCase):

  @parameterized.parameters([
      ('H', ConfidenceCategory.HIGH),
      ('M', ConfidenceCategory.MEDIUM),
      ('L', ConfidenceCategory.LOW),
      ('D', ConfidenceCategory.DISORDERED),
  ])
  def test_from_char_ok(self, char: str, expected: ConfidenceCategory):
    self.assertEqual(ConfidenceCategory.from_char(char), expected)

  @parameterized.parameters(['h', 'm', 'l', 'd', '', 'U', 'A'])
  def test_from_char_error(self, char: str):
    with self.assertRaises(ValueError):
      ConfidenceCategory.from_char(char)

  @parameterized.parameters([
      (ConfidenceCategory.HIGH, 'H'),
      (ConfidenceCategory.MEDIUM, 'M'),
      (ConfidenceCategory.LOW, 'L'),
      (ConfidenceCategory.DISORDERED, 'D'),
  ])
  def test_to_char_ok(self, category: ConfidenceCategory, char: str):
    self.assertEqual(category.to_char(), char)

  @parameterized.parameters([
      (95, ConfidenceCategory.HIGH),
      (85, ConfidenceCategory.MEDIUM),
      (60, ConfidenceCategory.LOW),
      (30, ConfidenceCategory.DISORDERED),
  ])
  def test_from_confidence_score_ok(
      self, score: float, expected: ConfidenceCategory
  ):
    self.assertEqual(ConfidenceCategory.from_confidence_score(score), expected)

  def test_from_confidence_score_error(self):
    with self.assertRaises(ValueError):
      ConfidenceCategory.from_confidence_score(-1)
    with self.assertRaises(ValueError):
      ConfidenceCategory.from_confidence_score(101)


if __name__ == '__main__':
  absltest.main()
