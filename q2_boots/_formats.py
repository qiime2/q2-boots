# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from collections.abc import Iterable, Iterator
import json
from pathlib import Path
import re
from typing import ClassVar, TypeAlias

from rachis import Coord
from rachis.plugin import SemanticType, ValidationError, model
from rachis.plugin.model import BinaryFileFormat, TextFileFormat
from rachis.sdk import parse_format
from rachis.util import duplicate

from q2_types.distance_matrix import DistanceMatrix, LSMatFormat
from q2_types.feature_table import BIOMV210Format, FeatureTable, Frequency
from q2_types.ordination import OrdinationFormat, PCoAResults
from q2_types.sample_data import (
    AlphaDiversity, AlphaDiversityFormat, SampleData,
)


_FORMAT_FILENAME = 'cell-format.json'
_ITERATION_PATHSPEC = r'iter_(0|[1-9][0-9]*)\.blob'
_CellFormat: TypeAlias = BinaryFileFormat | TextFileFormat


class ResampledBlobFormat(BinaryFileFormat):
    def _validate_(self, level):
        # ResampledDirFmt validates these bytes using the sidecar.
        pass


class ResampledDirFmt(model.DirectoryFormat):
    file_format: ClassVar[type[_CellFormat] | None] = None

    format_declaration = model.File(
        _FORMAT_FILENAME, format=ResampledBlobFormat,
    )
    iterations = model.FileCollection(
        _ITERATION_PATHSPEC, format=ResampledBlobFormat,
    )

    def __init__(self, path=None, mode='w'):
        super().__init__(path, mode=mode)
        if mode == 'r' and self.file_format is not None:
            self._require_cell_format(self.file_format)

    @iterations.set_path_maker
    def iteration_path(self, iteration):
        if type(iteration) is not int or iteration < 0:
            raise ValueError(f'Invalid iteration coordinate {iteration!r}')
        return f'iter_{iteration}.blob'

    def _read_cell_format(self):
        path = Path(self.path) / _FORMAT_FILENAME
        try:
            name = json.loads(path.read_text(encoding='utf-8'))['format']
        except (OSError, ValueError, TypeError, KeyError) as error:
            raise ValidationError(f'Invalid {_FORMAT_FILENAME}.') from error

        if not isinstance(name, str) or not name:
            raise ValidationError(f'Invalid cell format name {name!r}.')
        try:
            file_format = parse_format(name)
        except TypeError as error:
            raise ValidationError(f'Unknown cell format {name!r}.') from error

        return file_format

    def _require_cell_format(self, expected):
        actual = self._read_cell_format()
        if actual is not expected:
            raise ValidationError(
                f'{_FORMAT_FILENAME} declares {actual.__name__}, '
                f'expected {expected.__name__}.'
            )

    def _validate_(self, level):
        file_format = self._read_cell_format()
        for coord in self:
            path = self.iteration_path(**coord)
            file_format(path, mode='r').validate(level)

    def __iter__(self) -> Iterator[Coord]:
        iterations = []
        for path in Path(self.path).iterdir():
            match = re.fullmatch(_ITERATION_PATHSPEC, path.name)
            if match is not None and path.is_file():
                iterations.append(int(match[1]))
        return (Coord(iteration=i) for i in sorted(iterations))

    def _cell_path(self, coord: Coord) -> Path:
        path = self.iteration_path(**coord)
        if not path.is_file():
            raise KeyError(coord)
        return path

    @classmethod
    def _write_cells(
        cls, chunks: Iterable[tuple[Coord, _CellFormat]],
    ) -> 'ResampledDirFmt':
        file_format = cls.file_format
        if file_format is None:
            raise TypeError('Writing iterations requires a cell format.')
        result = ResampledDirFmt()
        root = Path(result.path)
        (root / _FORMAT_FILENAME).write_text(
            json.dumps({'format': file_format.__name__}) + '\n',
            encoding='utf-8',
        )
        for coord, view in chunks:
            path = result.iteration_path(**coord)
            duplicate(view.path, path)
        return result


class BiomIterationAxis(ResampledDirFmt):
    file_format = BIOMV210Format

    def __getitem__(self, coord: Coord) -> BIOMV210Format:
        return BIOMV210Format(self._cell_path(coord), mode='r')

    @classmethod
    def write(
        cls, chunks: Iterable[tuple[Coord, BIOMV210Format]],
    ) -> ResampledDirFmt:
        return super()._write_cells(chunks)


class AlphaDiversityIterationAxis(ResampledDirFmt):
    file_format = AlphaDiversityFormat

    def __getitem__(self, coord: Coord) -> AlphaDiversityFormat:
        return AlphaDiversityFormat(self._cell_path(coord), mode='r')

    @classmethod
    def write(
        cls, chunks: Iterable[tuple[Coord, AlphaDiversityFormat]],
    ) -> ResampledDirFmt:
        return super()._write_cells(chunks)


class DistanceMatrixIterationAxis(ResampledDirFmt):
    file_format = LSMatFormat

    def __getitem__(self, coord: Coord) -> LSMatFormat:
        return LSMatFormat(self._cell_path(coord), mode='r')

    @classmethod
    def write(
        cls, chunks: Iterable[tuple[Coord, LSMatFormat]],
    ) -> ResampledDirFmt:
        return super()._write_cells(chunks)


class PCoAIterationAxis(ResampledDirFmt):
    file_format = OrdinationFormat

    def __getitem__(self, coord: Coord) -> OrdinationFormat:
        return OrdinationFormat(self._cell_path(coord), mode='r')

    @classmethod
    def write(
        cls, chunks: Iterable[tuple[Coord, OrdinationFormat]],
    ) -> ResampledDirFmt:
        return super()._write_cells(chunks)


Resampled = SemanticType(
    'Resampled', field_names='data',
    field_members={'data': (
        FeatureTable[Frequency],
        SampleData[AlphaDiversity],
        DistanceMatrix,
        PCoAResults,
    )},
)


def validate_cell_format(file_format):
    def validate(data: ResampledDirFmt, level):
        data._require_cell_format(file_format)

    return validate
