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
from typing import Generic, TypeVar, get_args, get_origin

from rachis import Coord
from rachis.plugin import SemanticType, ValidationError, model
from rachis.sdk import parse_format
from rachis.util import duplicate

from q2_types.distance_matrix import DistanceMatrix
from q2_types.feature_table import FeatureTable, Frequency
from q2_types.ordination import PCoAResults
from q2_types.sample_data import AlphaDiversity, SampleData


_FORMAT_FILENAME = 'cell-format.json'
_ITERATION_PATHSPEC = r'iter_(?:0|[1-9][0-9]*)\.blob'
_CellFormat = TypeVar('_CellFormat',
                      bound=model.BinaryFileFormat | model.TextFileFormat)


class ResampledBlobFormat(model.BinaryFileFormat):
    def _validate_(self, level):
        # ResampledDirFmt validates these bytes using the sidecar.
        pass


class ResampledDirFmt(model.DirectoryFormat, Generic[_CellFormat]):
    file_format: type[_CellFormat] | None = None

    format_declaration = model.File(
        _FORMAT_FILENAME, format=ResampledBlobFormat,
    )
    iterations = model.FileCollection(
        _ITERATION_PATHSPEC, format=ResampledBlobFormat,
    )

    def __init_subclass__(cls, **kwargs):
        super().__init_subclass__(**kwargs)
        for base in vars(cls).get('__orig_bases__', ()):
            if get_origin(base) is ResampledDirFmt:
                file_format, = get_args(base)
                if isinstance(file_format, type):
                    cls.file_format = file_format

    def __init__(self, path=None, mode='w'):
        super().__init__(path, mode=mode)
        if mode == 'r' and self.file_format is not None:
            self.require_cell_format(self.file_format)

    @iterations.set_path_maker
    def iteration_path(self, iteration):
        return self.filename(iteration)

    @staticmethod
    def filename(iteration):
        if type(iteration) is not int or iteration < 0:
            raise ValueError(f'Invalid iteration coordinate {iteration!r}')
        return f'iter_{iteration}.blob'

    def iteration_files(self):
        return (path for path in Path(self.path).iterdir()
                if re.fullmatch(_ITERATION_PATHSPEC, path.name)
                and path.is_file())

    def read_cell_format(self):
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

    def require_cell_format(self, expected):
        actual = self.read_cell_format()
        if actual is not expected:
            raise ValidationError(
                f'{_FORMAT_FILENAME} declares {actual.__name__}, '
                f'expected {expected.__name__}.'
            )

    def _validate_(self, level):
        file_format = self.read_cell_format()
        for path in self.iteration_files():
            file_format(path, mode='r').validate(level)

    def __iter__(self) -> Iterator[Coord]:
        iterations = sorted(
            int(path.stem.removeprefix('iter_'))
            for path in self.iteration_files()
        )
        return (Coord(iteration=i) for i in iterations)

    def __getitem__(self, coord: Coord) -> _CellFormat:
        file_format = self.file_format
        if file_format is None:
            raise TypeError('Reading an iteration requires a cell format.')
        path = Path(self.path) / self.filename(coord.iteration)
        if not path.is_file():
            raise KeyError(coord)
        return file_format(path, mode='r')

    def iter_views(self, view_type):
        """Read the cells in iteration order as the requested view type."""
        file_format = self.read_cell_format()
        root = Path(self.path)
        for coord in self:
            path = root / self.filename(coord.iteration)
            yield file_format(path, mode='r').view(view_type)

    @classmethod
    def write(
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
            filename = result.filename(coord.iteration)
            duplicate(view.path, root / filename)
        return result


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
        data.require_cell_format(file_format)

    return validate
