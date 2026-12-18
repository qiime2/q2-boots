# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from skbio import OrdinationResults
import numpy as np

from rachis import Artifact, Visualization, Metadata
from rachis.plugin import IContext, CaptureHolder, get_np_random_seed

from q2_boots._alpha import (_validate_alpha_metric,
                             _is_phylogenetic_alpha_metric)
from q2_boots._beta import (_validate_beta_metric,
                            _is_phylogenetic_beta_metric)


def core_metrics(ctx: IContext,
                 table: Artifact,
                 sampling_depth: int,
                 metadata: Metadata,
                 n: int,
                 replacement: bool,
                 phylogeny: Artifact = None,
                 alpha_average_method: str = 'median',
                 beta_average_method: str = 'medoid',
                 pc_dimensions: int = 3,
                 color_by: str = None,
                 random_seed: CaptureHolder[int] = None) -> \
        tuple[
            Artifact, dict[str, Artifact], dict[str, Artifact],
            dict[str, Artifact], dict[str, Visualization], Visualization
        ]:
    random_int = CaptureHolder.get_or_set(random_seed, get_np_random_seed)
    resample_action = ctx.get_action('boots', 'resample')
    pcoa_action = ctx.get_action('diversity', 'pcoa')
    alpha_action = ctx.get_action('boots', 'alpha')
    beta_action = ctx.get_action('boots', 'beta')
    emperor_plot_action = ctx.get_action('emperor', 'plot')
    scatter_action = ctx.get_action('vizard', 'scatterplot_2d')

    alpha_metrics = ['pielou_e', 'observed_features', 'shannon']
    beta_metrics = ['braycurtis', 'jaccard']
    if phylogeny is not None:
        alpha_metrics.append('faith_pd')
        beta_metrics.extend(['unweighted_unifrac', 'weighted_unifrac'])
    # this validation step is unnecessary right now, but sets the stage for
    # user-provided metrics
    for alpha_metric in alpha_metrics:
        _validate_alpha_metric(alpha_metric, phylogeny)
    for beta_metric in beta_metrics:
        _validate_beta_metric(beta_metric, phylogeny)

    resampled_tables, = resample_action(table=table,
                                        sampling_depth=sampling_depth,
                                        n=n,
                                        replacement=replacement,
                                        random_seed=random_int)

    alpha_vectors = {}
    for metric in alpha_metrics:
        tree = phylogeny if _is_phylogenetic_alpha_metric(metric) else None
        avg_alpha_vec, = alpha_action(
            resampled_tables, metric=metric, phylogeny=tree,
            average_method=alpha_average_method,
        )
        alpha_vectors[metric] = avg_alpha_vec

    beta_dms = {}
    for metric in beta_metrics:
        tree = phylogeny if _is_phylogenetic_beta_metric(metric) else None
        avg_beta_dm, = beta_action(
            resampled_tables, metric=metric, phylogeny=tree,
            average_method=beta_average_method,
        )
        beta_dms[metric] = avg_beta_dm

    for avg_alpha_vec in alpha_vectors.values():
        metadata = avg_alpha_vec.view(Metadata).merge(metadata)

    pcoas = {}
    emperor_plots = {}
    for key, dm in beta_dms.items():
        pcoa_results, = pcoa_action(dm)
        pcoas[key] = pcoa_results
        emperor_plot, = emperor_plot_action(pcoa=pcoa_results,
                                            metadata=metadata)
        emperor_plots[key] = emperor_plot

    for pcoa, name in zip(pcoas.values(), beta_metrics):
        pc_result = pcoa.view(OrdinationResults)
        prop_explained = pc_result.proportion_explained[:pc_dimensions].values
        # replace nan with 0.0 (indicating no variation explained) - this
        # prevents failure in situations of extreme low diversity (like the
        # usage example), and only impacts the scatter plot (not the actual
        # ordination results being produced by the action)
        prop_explained = np.nan_to_num(prop_explained)
        pc_result = pcoa.view(Metadata).to_dataframe().iloc[:, :pc_dimensions]
        pc_result.columns = ['{0} {1} ({2}%)'.format(name, c, int(p * 100)) for
                             c, p in zip(pc_result.columns, prop_explained)]
        metadata = Metadata(pc_result).merge(metadata)

    scatter_plot, = scatter_action(metadata=metadata, color_by=color_by)

    return (resampled_tables, alpha_vectors, beta_dms, pcoas, emperor_plots,
            scatter_plot)
