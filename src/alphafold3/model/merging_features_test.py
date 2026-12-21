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

"""Tests for merging_features."""

from absl.testing import absltest
from alphafold3.model import merging_features
import numpy as np


class MergingFeaturesTest(absltest.TestCase):

  def test_merge_msa_features_all_seq_present(self):
    chains = [
        {'msa_all_seq': np.array([[1, 2], [3, 4]], dtype=np.int32)},
        {'msa_all_seq': np.array([[5], [6]], dtype=np.int32)},
    ]
    merged = merging_features.merge_msa_features('msa_all_seq', chains)
    np.testing.assert_array_equal(
        merged, np.array([[1, 2, 5], [3, 4, 6]], dtype=np.int32)
    )

  def test_merge_msa_features_all_seq_missing_in_later_chain(self):
    chains = [
        {'msa_all_seq': np.array([[1, 2], [3, 4]], dtype=np.int32)},
        {},
    ]
    merged = merging_features.merge_msa_features('msa_all_seq', chains)
    np.testing.assert_array_equal(
        merged, np.array([[1, 2], [3, 4]], dtype=np.int32)
    )
    self.assertEqual(merged.dtype, np.int32)

  def test_merge_msa_features_unpaired_pads_to_max(self):
    chains = [
        {'msa': np.array([[1, 2]], dtype=np.int32)},
        {'msa': np.array([[3], [4]], dtype=np.int32)},
    ]
    merged = merging_features.merge_msa_features('msa', chains)
    self.assertEqual(merged.shape, (2, 3))
    np.testing.assert_array_equal(merged[0], np.array([1, 2, 3], dtype=np.int32))
    np.testing.assert_array_equal(
        merged[1],
        np.array(
            [
                merging_features.MSA_PAD_VALUES['msa'],
                merging_features.MSA_PAD_VALUES['msa'],
                4,
            ],
            dtype=np.int32,
        ),
    )


if __name__ == '__main__':
  absltest.main()
