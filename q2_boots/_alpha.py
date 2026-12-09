# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from typing import Annotated, Optional

import biom
import pandas as pd

from rachis import Artifact
from rachis.plugin import ForEach, IContext, CaptureHolder, get_np_random_seed
from rachis.plugin.util import transform

from q2_diversity_lib import alpha as alpha_lib
from q2_diversity_lib.alpha import METRICS
from q2_types.feature_table import BIOMV210Format, FeatureTable, Frequency
from q2_types.sample_data import AlphaDiversityFormat
from q2_types.tree import NewickFormat

from ._formats import AlphaDiversityIterationAxis, ResampledDirFmt


def alpha_resampled(
    table: Annotated[BIOMV210Format, ForEach['iteration']],
    metric: str,
    phylogeny: Optional[NewickFormat] = None,
) -> Annotated[AlphaDiversityFormat, ForEach['iteration']]:
    _validate_alpha_metric(metric, phylogeny)

    if _is_phylogenetic_alpha_metric(metric):
        func_name = METRICS['NAME_TRANSLATIONS'][metric]
        alpha_implementation = getattr(alpha_lib, func_name)
        return alpha_implementation(table, phylogeny)

    counts = table.view(biom.Table)
    if metric in METRICS['NONPHYLO']['IMPL']:
        func_name = METRICS['NAME_TRANSLATIONS'][metric]
        alpha_implementation = getattr(alpha_lib, func_name)
        vector = alpha_implementation(counts)
    else:
        vector = alpha_lib.alpha_passthrough(counts, metric=metric)
    return transform(vector, to_type=AlphaDiversityFormat)


def alpha_average(data: ResampledDirFmt, average_method: str) -> pd.Series:
    if average_method == "median":
        average = pd.DataFrame.median
    elif average_method == "mean":
        average = pd.DataFrame.mean
    else:
        raise KeyError(f"Invalid average method: '{average_method}'. "
                       "Valid choices are 'median' and 'mean'.")
    axis = AlphaDiversityIterationAxis(data.path, mode='r')
    vectors = pd.DataFrame(axis[coord].view(pd.Series) for coord in axis)
    result = average(vectors, axis=0)
    result.name = vectors.index[0]
    return result


def alpha(
    ctx: IContext,
    table: Artifact,
    metric: str,
    sampling_depth: Optional[int] = None,
    n: Optional[int] = None,
    replacement: Optional[bool] = None,
    phylogeny: Artifact = None,
    average_method: str = 'median',
    random_seed: CaptureHolder[int] = None,
) -> Artifact:
    _validate_alpha_metric(metric, phylogeny)

    if table.type <= FeatureTable[Frequency]:
        if sampling_depth is None or n is None or replacement is None:
            raise ValueError(
                'sampling_depth, n, and replacement are required when '
                'resampling a feature table.'
            )
        resample_action = ctx.get_action('boots', 'resample')
        random_int = CaptureHolder.get_or_set(random_seed, get_np_random_seed)
        table, = resample_action(
            table, sampling_depth=sampling_depth, n=n,
            replacement=replacement, random_seed=random_int,
        )
    else:
        CaptureHolder.set_value(random_seed, None, overwrite=True)

    alpha_action = ctx.get_action('boots', 'alpha_resampled')
    alpha_average_action = ctx.get_action('boots', 'alpha_average')
    alphas, = alpha_action(table, metric, phylogeny=phylogeny)
    result, = alpha_average_action(alphas, average_method)

    return result


def _validate_alpha_metric(metric, phylogeny):
    if _is_phylogenetic_alpha_metric(metric) and phylogeny is None:
        raise ValueError(f'Metric {metric} requires a phylogenetic tree.')


def _is_phylogenetic_alpha_metric(metric):
    return metric in (METRICS['PHYLO']['IMPL'] | METRICS['PHYLO']['UNIMPL'])
