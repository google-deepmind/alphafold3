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

"""Reads Chemical Components gz file and generates a CCD MessagePack file."""

from collections.abc import Sequence
import gzip
import sys

from alphafold3.cpp import cif_dict
import msgpack
import tqdm


def main(argv: Sequence[str]) -> None:
  if len(argv) != 3:
    raise ValueError('Must specify input_file components.cif and output_file')

  _, input_file, output_file = argv

  print(f'Parsing {input_file}', flush=True)
  if input_file.endswith('.gz'):
    opener = gzip.open
  else:
    opener = open

  with opener(input_file, 'rb') as f:
    whole_file = f.read()

  parsed_items = sorted(
      tqdm.tqdm(
          cif_dict.parse_multi_data_cif(whole_file).items(), disable=None
      ),
      key=lambda item: item[0],
  )
  assert len(parsed_items) == whole_file.count(b'data_')
  del whole_file  # No longer needed, don't consume RAM unnecessarily.

  print(f'Writing {output_file}', flush=True)
  packer = msgpack.Packer()
  with open(output_file, 'wb') as f:
    f.write(packer.pack_map_header(len(parsed_items)))
    for key, value in parsed_items:
      inner_dict = dict(sorted(value.to_dict().items()))
      f.write(packer.pack(key))
      f.write(packer.pack(inner_dict))
  print('Done', flush=True)

if __name__ == '__main__':
  main(sys.argv)
