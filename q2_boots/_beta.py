# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

import math
from typing import Annotated, Optional
import warnings

import biom
import numpy as np
import skbio

from rachis import Artifact
from rachis.plugin import ForEach, IContext, CaptureHolder, get_np_random_seed
from rachis.plugin.util import transform

from q2_diversity_lib import beta as beta_lib
from q2_diversity_lib.beta import METRICS
from q2_types.distance_matrix import LSMatFormat
from q2_types.feature_table import BIOMV210Format, FeatureTable, Frequency
from q2_types.tree import NewickFormat

from ._formats import DistanceMatrixIterationAxis, ResampledDirFmt


_METRIC_MOD_DEFAULTS = {
    'bypass_tips': False,
    'pseudocount': 1,
    'alpha': None,
    'variance_adjusted': False
}


def beta_resampled(
    table: Annotated[BIOMV210Format, ForEach['iteration']],
    metric: str,
    phylogeny: Optional[NewickFormat] = None,
    bypass_tips: bool = _METRIC_MOD_DEFAULTS['bypass_tips'],
    pseudocount: int = _METRIC_MOD_DEFAULTS['pseudocount'],
    alpha: Optional[float] = _METRIC_MOD_DEFAULTS['alpha'],
    variance_adjusted: bool = _METRIC_MOD_DEFAULTS['variance_adjusted'],
) -> Annotated[LSMatFormat, ForEach['iteration']]:
    _validate_beta_metric(metric, phylogeny, alpha)

    names = METRICS['NAME_TRANSLATIONS']
    if _is_phylogenetic_beta_metric(metric):
        if metric in METRICS['PHYLO']['IMPL'] and not variance_adjusted:
            beta_implementation = getattr(beta_lib, names[metric])
            return beta_implementation(table, phylogeny,
                                       bypass_tips=bypass_tips)
        return beta_lib.beta_phylogenetic_passthrough(
            table, phylogeny, metric=metric,
            variance_adjusted=variance_adjusted, alpha=alpha,
            bypass_tips=bypass_tips,
        )

    counts = table.view(biom.Table)
    if metric in METRICS['NONPHYLO']['IMPL']:
        matrix = getattr(beta_lib, names[metric])(counts)
    else:
        matrix = beta_lib.beta_passthrough(counts, metric=metric,
                                           pseudocount=pseudocount)
    return transform(matrix, to_type=LSMatFormat)


def beta_average(data: ResampledDirFmt,
                 average_method: str) -> skbio.DistanceMatrix:
    axis = DistanceMatrixIterationAxis(data.path, mode='r')
    matrices = [axis[coord].view(skbio.DistanceMatrix) for coord in axis]
    if average_method == 'medoid':
        warnings.warn('The current implementation of medoid may require '
                      'prohibitively large amounts of memory for large data '
                      'sets or large values of `n`. You can track progress '
                      'on this issue here: '
                      'https://github.com/caporaso-lab/q2-boots/issues/10')
        return _medoid(matrices)
    elif average_method == 'non-metric-mean':
        return _per_cell_average(matrices, 'mean')
    elif average_method == 'non-metric-median':
        return _per_cell_average(matrices, 'median')
    else:
        raise ValueError(f"Unknown average method {average_method}. "
                         "Available options are non-metric-median, non-metric-"
                         "mean, and medoid.")


def beta(
    ctx: IContext,
    table: Artifact,
    metric: str,
    sampling_depth: Optional[int] = None,
    n: Optional[int] = None,
    replacement: Optional[bool] = None,
    average_method: str = 'medoid',
    phylogeny: Artifact = None,
    bypass_tips: bool = _METRIC_MOD_DEFAULTS['bypass_tips'],
    pseudocount: int = _METRIC_MOD_DEFAULTS['pseudocount'],
    alpha: Optional[float] = _METRIC_MOD_DEFAULTS['alpha'],
    variance_adjusted: bool = _METRIC_MOD_DEFAULTS['variance_adjusted'],
    random_seed: CaptureHolder[int] = None,
) -> Artifact:
    _validate_beta_metric(metric, phylogeny, alpha)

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

    beta_action = ctx.get_action('boots', 'beta_resampled')
    beta_average_action = ctx.get_action('boots', 'beta_average')
    dms, = beta_action(
        table, metric, phylogeny=phylogeny, bypass_tips=bypass_tips,
        pseudocount=pseudocount, alpha=alpha,
        variance_adjusted=variance_adjusted,
    )
    result, = beta_average_action(dms, average_method)

    return result


def _per_cell_average(a, average_method):
    shape = a[0].shape
    ids = a[0].ids
    if average_method == 'median':
        average_fn = np.median
    elif average_method == 'mean':
        average_fn = np.mean
    else:
        raise ValueError(f"Unknown average method {average_method}. "
                         "Available options are median and mean.")
    condensed_dms = np.asarray([dm.condensed_form() for dm in a])
    average_condensed_dm = average_fn(condensed_dms, axis=0)

    result = np.zeros(shape)
    dm_indices = np.triu_indices(shape[0], 1)
    result[(dm_indices[0], dm_indices[1])] = average_condensed_dm
    result[(dm_indices[1], dm_indices[0])] = average_condensed_dm

    return skbio.DistanceMatrix(result, ids=ids)


def _medoid(a):
    if len(a) == 0:
        raise ValueError("No distance matrices provided.")

    for i in range(len(a) - 1):
        if a[i].size != a[i + 1].size:
            raise ValueError("Not all distance matrices are the same size.")
        if a[i].ids != a[i + 1].ids:
            raise ValueError("Not all distance matrices share the same ids.")

    condensed_dms = np.asarray([dm.condensed_form() for dm in a])
    sums = np.zeros(len(condensed_dms))

    for i in range(len(condensed_dms)):
        for j in range(i):
            distance = math.dist(condensed_dms[i], condensed_dms[j])
            sums[i] += distance
            sums[j] += distance

    return a[np.argmin(sums)]


def _validate_beta_metric(metric, phylogeny, alpha=None):
    if _is_phylogenetic_beta_metric(metric):
        if phylogeny is None:
            raise ValueError(f'Metric {metric} requires a phylogenetic tree.')
        if alpha is not None and metric != 'generalized_unifrac':
            raise ValueError('The alpha parameter is only allowed when the '
                             'choice of metric is generalized_unifrac')


def _is_phylogenetic_beta_metric(metric):
    return metric in METRICS['PHYLO']['IMPL'] | METRICS['PHYLO']['UNIMPL']
