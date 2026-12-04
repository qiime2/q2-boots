# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------
from random import Random
from typing import Annotated

import biom

from rachis import Artifact
from rachis.plugin import (
    IContext, CaptureHolder, get_np_random_seed, NP_RNG_BITS, ForEach
)


def resample(ctx: IContext,
             table: Artifact,
             sampling_depth: int,
             n: int,
             replacement: bool,
             random_seed: CaptureHolder[int] = None) -> Artifact:
    filter_samples = ctx.get_action('feature_table', 'filter_samples')
    resample_draws = ctx.get_action('boots', '_resample')

    random_int = CaptureHolder.get_or_set(random_seed, get_np_random_seed)
    filtered_table, = filter_samples(
        table=table,
        min_frequency=sampling_depth,
        filter_empty_features=True,
        allow_empty_table=False,
    )
    result, = resample_draws(
        table=filtered_table,
        sampling_depth=sampling_depth,
        iteration=n,
        replacement=replacement,
        random_seed=random_int,
    )

    return result


def _resample(
    table: biom.Table,
    sampling_depth: int,
    iteration: Annotated[int, ForEach['iteration']],
    replacement: bool,
    random_seed: int,
) -> Annotated[biom.Table, ForEach['iteration']]:
    """Draw one table from samples already filtered to the sampling depth."""
    # Mix the master seed before combining it with the iteration index.
    shared_mask = Random(random_seed).getrandbits(NP_RNG_BITS)
    cell_seed = shared_mask ^ iteration

    return table.subsample(
        sampling_depth, axis='sample', by_id=False,
        with_replacement=replacement, seed=cell_seed,
    )
