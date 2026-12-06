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

"""Behavior tests for AlphaFold 3 output naming and ranking."""

import csv
from pathlib import Path
import tempfile
from types import SimpleNamespace
import unittest
from unittest import mock

import numpy as np
import run_alphafold


class WriteOutputsTest(unittest.TestCase):

  def _write_outputs(self, seeds, output_dir):
    results = []
    for index, seed in enumerate(seeds):
      sample = SimpleNamespace(
          marker=str(index), metadata={'ranking_score': float(index)}
      )
      results.append(
          run_alphafold.ResultsForSeed(
              seed=seed,
              inference_results=[sample],
              full_fold_input=None,
              embeddings={'single_embeddings': np.asarray([index])},
              distogram=np.asarray([index], dtype=np.float32),
          )
      )

    def write_output(*, inference_result, output_dir, name, **kwargs):
      (Path(output_dir) / f'{name}.txt').write_text(inference_result.marker)

    with mock.patch.object(
        run_alphafold.post_processing, 'write_output', side_effect=write_output
    ):
      run_alphafold.write_outputs(results, output_dir, 'test')

  def test_repeated_seeds_preserve_outputs_and_ranking_identity(self):
    with tempfile.TemporaryDirectory() as temp_dir:
      root = Path(temp_dir)
      self._write_outputs([9, 10, 9, 9], root)
      labels = [
          'seed-9',
          'seed-10',
          'seed-9_occurrence-1',
          'seed-9_occurrence-2',
      ]
      for index, label in enumerate(labels):
        sample = root / f'{label}_sample-0' / f'test_{label}_sample-0.txt'
        self.assertEqual(sample.read_text(), str(index))
        distogram = root / f'{label}_distogram' / f'test_{label}_distogram.npz'
        with np.load(distogram) as data:
          np.testing.assert_array_equal(data['distogram'], [index])
        embeddings = (
            root / f'{label}_embeddings' / f'test_{label}_embeddings.npz'
        )
        with np.load(embeddings) as data:
          np.testing.assert_array_equal(data['single_embeddings'], [index])
      with (root / 'test_ranking_scores.csv').open() as f:
        reader = csv.DictReader(f)
        self.assertEqual(
            reader.fieldnames,
            ['seed', 'sample', 'ranking_score', 'seed_occurrence'],
        )
        rows = list(reader)
      self.assertEqual(
          [r['seed_occurrence'] for r in rows], ['0', '0', '1', '2']
      )
      self.assertEqual([r['seed'] for r in rows], ['9', '10', '9', '9'])
      self.assertEqual([r['sample'] for r in rows], ['0'] * 4)
      self.assertEqual(
          [r['ranking_score'] for r in rows], ['0.0', '1.0', '2.0', '3.0']
      )
      self.assertEqual((root / 'test.txt').read_text(), '3')

  def test_unique_seeds_keep_existing_paths_and_csv_header(self):
    with tempfile.TemporaryDirectory() as temp_dir:
      root = Path(temp_dir)
      self._write_outputs([9, 10], root)
      self.assertTrue(
          (root / 'seed-9_sample-0' / 'test_seed-9_sample-0.txt').exists()
      )
      self.assertTrue(
          (root / 'seed-10_sample-0' / 'test_seed-10_sample-0.txt').exists()
      )
      with (root / 'test_ranking_scores.csv').open() as f:
        self.assertEqual(
            next(csv.reader(f)), ['seed', 'sample', 'ranking_score']
        )


if __name__ == '__main__':
  unittest.main()
