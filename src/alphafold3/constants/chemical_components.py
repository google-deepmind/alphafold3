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

"""Chemical Components found in PDB (CCD) constants."""

import collections
from collections.abc import ItemsView, Iterator, KeysView, Mapping, Sequence, ValuesView
import dataclasses
import os

from alphafold3.common import resources
from alphafold3.common import thread_safe
from alphafold3.cpp import cif_dict
import msgpack

_CCD_MSGPACK_FILE = resources.filename(
    resources.ROOT / 'constants/converters/ccd.msgpack'
)


class _LazyCcdMsgpack(Mapping[str, Mapping[str, Sequence[str]]]):
  """A CCD MessagePack file whose entries are only decoded when accessed.

  Decoding the whole CCD takes several seconds and a few GB of RAM, while a
  prediction only needs a handful of components. So only the byte range of
  each entry is recorded up front, and each entry is decoded on first access.
  The file must therefore not change while this mapping is in use.
  """

  def __init__(self, path: os.PathLike[str] | str):
    self._path = os.path.abspath(path)
    self._spans: dict[str, tuple[int, int]] = {}
    self._entries: dict[str, Mapping[str, Sequence[str]]] = {}
    with open(self._path, 'rb') as f:
      unpacker = msgpack.Unpacker(f)
      for _ in range(unpacker.read_map_header()):
        key = unpacker.unpack()
        start = unpacker.tell()
        unpacker.skip()
        self._spans[key] = (start, unpacker.tell())

  def __getitem__(self, key: str) -> Mapping[str, Sequence[str]]:
    entry = self._entries.get(key)
    if entry is None:
      start, end = self._spans[key]
      with open(self._path, 'rb') as f:
        f.seek(start)
        entry = msgpack.unpackb(f.read(end - start))
      # If threads race to decode the same entry, all get the first one stored.
      entry = self._entries.setdefault(key, entry)
    return entry

  def __contains__(self, key: object) -> bool:
    return key in self._spans

  def __iter__(self) -> Iterator[str]:
    return iter(self._spans)

  def __len__(self) -> int:
    return len(self._spans)


@thread_safe.cache_once
def _load_ccd_msgpack_cached() -> _LazyCcdMsgpack:
  """Indexes the CCD MessagePack file once and caches the result."""
  return _LazyCcdMsgpack(_CCD_MSGPACK_FILE)


class Ccd(Mapping[str, Mapping[str, Sequence[str]]]):
  """Chemical Components found in PDB (CCD) constants.

  See https://academic.oup.com/bioinformatics/article/31/8/1274/212200 for CCD
  CIF format documentation.

  Wraps the dict to prevent accidental mutation.
  """

  __slots__ = ('_dict', '_ccd_msgpack_path')

  def __init__(
      self,
      ccd_msgpack_path: os.PathLike[str] | None = None,
      user_ccd: str | None = None,
  ):
    """Initialises the chemical components dictionary.

    Args:
      ccd_msgpack_path: Path to the CCD MessagePack file. If None, uses the
        default CCD MessagePack file included in the source code.
      user_ccd: A string containing the user-provided CCD. This has to conform
        to the same format as the CCD, see https://www.wwpdb.org/data/ccd. If
        provided, takes precedence over the CCD for the the same key. This can
        be used to override specific entries in the CCD if desired.
    """
    self._ccd_msgpack_path = ccd_msgpack_path or _CCD_MSGPACK_FILE
    if ccd_msgpack_path is None:
      base_ccd = _load_ccd_msgpack_cached()
    else:
      base_ccd = _LazyCcdMsgpack(ccd_msgpack_path)

    if user_ccd is not None:
      if not user_ccd:
        raise ValueError('User CCD cannot be an empty string.')
      user_ccd_cifs = {
          key: value.to_dict()
          for key, value in cif_dict.parse_multi_data_cif(user_ccd).items()
      }
      # Layer the user modifications over the base CCD so the base CCD is not
      # mutated across different instances of the class.
      self._dict = collections.ChainMap(user_ccd_cifs, base_ccd)  # pyrefly: ignore[bad-argument-type]
    else:
      self._dict = base_ccd

  def __getitem__(self, key: object) -> Mapping[str, Sequence[str]]:
    if not isinstance(key, str):
      raise TypeError(f'The CCD key must be a string, got {type(key)}')
    return self._dict[key]

  def __contains__(self, key: object) -> bool:
    return key in self._dict

  def __iter__(self) -> Iterator[str]:
    return self._dict.__iter__()

  def __len__(self) -> int:
    return len(self._dict)

  def __hash__(self) -> int:
    return id(self)  # Ok since this is immutable.

  def get(  # pyrefly: ignore[bad-override]
      self, key: str, default: None | Mapping[str, Sequence[str]] = None
  ) -> Mapping[str, Sequence[str]] | None:
    return self._dict.get(key, default)

  def items(self) -> ItemsView[str, Mapping[str, Sequence[str]]]:
    return self._dict.items()

  def values(self) -> ValuesView[Mapping[str, Sequence[str]]]:
    return self._dict.values()

  def keys(self) -> KeysView[str]:
    return self._dict.keys()


@dataclasses.dataclass(frozen=True, slots=True, kw_only=True)
class ComponentInfo:
  name: str
  type: str
  pdbx_synonyms: str
  formula: str
  formula_weight: str
  mon_nstd_parent_comp_id: str
  mon_nstd_flag: str
  pdbx_smiles: str


def mmcif_to_info(mmcif: Mapping[str, Sequence[str]]) -> ComponentInfo:
  """Converts CCD mmCIFs to component info. Missing fields are left empty."""
  names = mmcif['_chem_comp.name']
  types = mmcif['_chem_comp.type']
  mon_nstd_parent_comp_ids = mmcif['_chem_comp.mon_nstd_parent_comp_id']
  pdbx_synonyms = mmcif['_chem_comp.pdbx_synonyms']
  formulas = mmcif['_chem_comp.formula']
  formula_weights = mmcif['_chem_comp.formula_weight']

  def front_or_empty(values: Sequence[str]) -> str:
    return values[0] if values else ''

  type_ = front_or_empty(types)
  mon_nstd_parent_comp_id = front_or_empty(mon_nstd_parent_comp_ids)
  if type_.lower() == 'non-polymer':
    # Unset for non-polymers, e.g. water or ions.
    mon_nstd_flag = '.'
  elif mon_nstd_parent_comp_id == '?':
    # A standard component - it doesn't have a standard parent, e.g. MET.
    mon_nstd_flag = 'y'
  else:
    # A non-standard component, e.g. MSE.
    mon_nstd_flag = 'n'

  # Default SMILES is the canonical SMILES, but we fall back to the SMILES if a
  # canonical SMILES is not available. Of canonical SMILES, we prefer ones from
  # the OpenEye OEToolkits program.
  canonical_pdbx_smiles = ''
  fallback_pdbx_smiles = ''
  descriptor_types = mmcif.get('_pdbx_chem_comp_descriptor.type', [])
  descriptors = mmcif.get('_pdbx_chem_comp_descriptor.descriptor', [])
  programs = mmcif.get('_pdbx_chem_comp_descriptor.program', [])
  for descriptor_type, descriptor, program in zip(
      descriptor_types, descriptors, programs
  ):
    if descriptor_type == 'SMILES_CANONICAL':
      if (not canonical_pdbx_smiles) or program == 'OpenEye OEToolkits':
        canonical_pdbx_smiles = descriptor
    if not fallback_pdbx_smiles and descriptor_type == 'SMILES':
      fallback_pdbx_smiles = descriptor
  pdbx_smiles = canonical_pdbx_smiles or fallback_pdbx_smiles

  return ComponentInfo(
      name=front_or_empty(names),
      type=type_,
      pdbx_synonyms=front_or_empty(pdbx_synonyms),
      formula=front_or_empty(formulas),
      formula_weight=front_or_empty(formula_weights),
      mon_nstd_parent_comp_id=mon_nstd_parent_comp_id,
      mon_nstd_flag=mon_nstd_flag,
      pdbx_smiles=pdbx_smiles,
  )


@thread_safe.thread_local_lru_cache(maxsize=128)
def component_name_to_info(ccd: Ccd, res_name: str) -> ComponentInfo | None:
  component = ccd.get(res_name)
  if component is None:
    return None
  return mmcif_to_info(component)


def type_symbol(ccd: Ccd, res_name: str, atom_name: str) -> str:
  """Returns the element type for the given component name and atom name.

  Args:
    ccd: The chemical components dictionary.
    res_name: The component name, e.g. ARG.
    atom_name: The atom name, e.g. CB, OXT, or NH1.

  Returns:
    Element type, e.g. C for (ARG, CB), O for (ARG, OXT), N for (ARG, NH1).
  """
  res = ccd.get(res_name)
  if res is None:
    return '?'
  try:
    return res['_chem_comp_atom.type_symbol'][
        res['_chem_comp_atom.atom_id'].index(atom_name)
    ]
  except (ValueError, IndexError, KeyError):
    return '?'
