# ----------------------------------------------------------------------------
# Copyright (c) 2024, Caporaso Lab (https://cap-lab.bio).
#
# Distributed under the terms of the Modified BSD License.
#
# The full license is in the file LICENSE, distributed with this software.
# ----------------------------------------------------------------------------

from qiime2.plugin import (Plugin, Int, Range, Collection, Str, Choices, Bool,
                           Float, Metadata, Visualization, Citations, List)
from rachis.plugin import ForEach

from q2_types.feature_table import BIOMV210Format, FeatureTable, Frequency
from q2_types.feature_data import (
    FeatureData, Sequence, RNASequence, ProteinSequence, LinkedSequence
)
from q2_types.sample_data import (
    AlphaDiversity, AlphaDiversityFormat, SampleData,
)

from q2_types.tree import Phylogeny, Rooted

from q2_diversity_lib.alpha import METRICS as alpha_metrics
from q2_diversity_lib.beta import METRICS as beta_metrics
from q2_types.distance_matrix import DistanceMatrix, LSMatFormat
from q2_types.ordination import OrdinationFormat, PCoAResults

import q2_boots
from q2_boots._examples import (_resample_bootstrap_example,
                                _resample_rarefaction_example,
                                _alpha_rarefaction_example,
                                _alpha_bootstrap_example,
                                _beta_bootstrap_example,
                                _beta_rarefaction_example,
                                _core_metrics_bootstrap_example,
                                _core_metrics_rarefaction_example,
                                _kmer_diversity_bootstrap_example)
from q2_boots._resample import _resample
from q2_boots._resampled import (
    Resampled, ResampledBlobFormat, ResampledDirFmt, validate_cell_format,
)

citations = Citations.load("citations.bib", package='q2_boots')

plugin = Plugin(
    name='boots',
    version=q2_boots.__version__,
    website='https://library.qiime2.org/plugins/caporaso-lab/q2-boots',
    package='q2_boots',
    short_description=('Bootstrapped and rarefaction-based diversity '
                       'analyses.'),
    description=('A plugin providing bootstrapped and rarefaction-based '
                 '(i.e., resampled) diversity analyses, designed to mirror '
                 'the interface of q2-diversity.'),
    citations=[citations['Raspet2025']]
)

plugin.register_semantic_types(Resampled)
plugin.register_formats(ResampledDirFmt, ResampledBlobFormat)

plugin.register_artifact_class(
    Resampled[FeatureTable[Frequency]],
    ResampledDirFmt,
    description='Feature tables indexed by resampling iteration.',
    axes={ForEach['iteration']: ResampledDirFmt[BIOMV210Format]},
)
plugin.register_validator(Resampled[FeatureTable[Frequency]])(
    validate_cell_format(BIOMV210Format),
)

plugin.register_artifact_class(
    Resampled[SampleData[AlphaDiversity]],
    ResampledDirFmt,
    description='Alpha diversity vectors indexed by resampling iteration.',
    axes={ForEach['iteration']: ResampledDirFmt[AlphaDiversityFormat]},
)
plugin.register_validator(Resampled[SampleData[AlphaDiversity]])(
    validate_cell_format(AlphaDiversityFormat),
)

plugin.register_artifact_class(
    Resampled[DistanceMatrix],
    ResampledDirFmt,
    description='Distance matrices indexed by resampling iteration.',
    axes={ForEach['iteration']: ResampledDirFmt[LSMatFormat]},
)
plugin.register_validator(Resampled[DistanceMatrix])(
    validate_cell_format(LSMatFormat),
)

plugin.register_artifact_class(
    Resampled[PCoAResults],
    ResampledDirFmt,
    description='PCoA results indexed by resampling iteration.',
    axes={ForEach['iteration']: ResampledDirFmt[OrdinationFormat]},
)
plugin.register_validator(Resampled[PCoAResults])(
    validate_cell_format(OrdinationFormat),
)


_feature_table_description = 'The input feature table.'
_phylogeny_description = (
    'The phylogenetic tree to use in phylogenetic diversity '
    'calculations. All feature ids in `table` must be present in '
    'this tree, but this tree can contain feature ids that are '
    'not present in `table`.')
_sampling_depth_description = (
    'The total number of observations that each sample in `table` should be '
    'resampled to. Samples where the total number of observations in `table` '
    'is less than `sampling_depth` will be not be included in the output '
    'tables.')
_n_description = 'The number of resampled tables that should be generated.'
_replacement_description = (
    'Resample `table` with replacement (i.e., bootstrap) or without '
    'replacement (i.e., rarefaction).')
_random_seed_description = (
    'Seed used in random number generation. Pass the same seed to get the '
    'same results. Defaults to None for random results.')
_pc_dimensions_description = (
    'Number of principal coordinate dimensions to present in the 2D '
    'scatterplot.')
_color_by_description = (
    'Categorical measure from the input Metadata that should be used for '
    'color-coding the 2D scatterplot.')
_scatter_plot_description = (
    '2D scatter plot including alpha diversity and pcoa results for all '
    'selected metrics.')

# Resampling

plugin.methods.register_function(
    function=_resample,
    inputs={'table': FeatureTable[Frequency]},
    parameters={
        'sampling_depth': Int % Range(1, None),
        'iteration': Int % Range(1, None),
        'replacement': Bool,
        'random_seed': Int,
    },
    outputs={'resampled_tables': Resampled[FeatureTable[Frequency]]},
    input_descriptions={
        'table': 'Feature table with samples filtered to the sampling depth.',
    },
    parameter_descriptions={
        'sampling_depth': _sampling_depth_description,
        'iteration': _n_description,
        'replacement': _replacement_description,
        'random_seed': _random_seed_description,
    },
    output_descriptions={
        'resampled_tables': 'One feature table per resampling iteration.',
    },
    name='Draw resampled feature tables.',
    description='Draw one feature table per iteration from a filtered table.',
)

plugin.pipelines.register_function(
    function=q2_boots.resample,
    inputs={'table': FeatureTable[Frequency]},
    parameters={
        'sampling_depth': Int % Range(1, None),
        'n': Int % Range(1, None),
        'replacement': Bool,
        'random_seed': Int,
    },
    outputs={'resampled_tables': Resampled[FeatureTable[Frequency]]},
    input_descriptions={'table': _feature_table_description},
    parameter_descriptions={
        'sampling_depth': _sampling_depth_description,
        'n': _n_description,
        'replacement': _replacement_description,
        'random_seed': _random_seed_description,
    },
    output_descriptions={
        'resampled_tables': 'The `n` tables indexed by resampling iteration.',
    },
    name='Resample a feature table.',
    description=('Resample `table` to `sampling_depth` total observations '
                 'with replacement (i.e., bootstrapping) '
                 'or without replacement (i.e., rarefaction) '
                 '`n` times. The output contains one feature table per '
                 'iteration.'),
    examples={
        'Generate 10 bootstrapped tables.': _resample_bootstrap_example,
        'Generate 10 rarefied tables.': _resample_rarefaction_example
    }
)

_alpha_average_parameters = {
    'average_method': Str % Choices('mean', 'median')
}

_alpha_average_parameter_descriptions = {
    'average_method': 'Method to use for averaging.'
}

_average_alpha_diversity_description = (
    'The average alpha diversity vector.')

plugin.methods.register_function(
    function=q2_boots.alpha_average,
    inputs={
        'data': Resampled[SampleData[AlphaDiversity]],
    },
    parameters=_alpha_average_parameters,
    outputs={
        'average_alpha_diversity': SampleData[AlphaDiversity]
    },
    input_descriptions={
        'data': 'Alpha diversity vectors indexed by resampling iteration.',
    },
    output_descriptions={
        'average_alpha_diversity': _average_alpha_diversity_description

    },
    parameter_descriptions=_alpha_average_parameter_descriptions,
    name='Average alpha diversity vectors.',
    description=('Compute the per-sample average alpha diversity across '
                 'resampling iterations.')
)

_alpha_metric = Str % Choices(
    alpha_metrics['NONPHYLO']['IMPL'] | alpha_metrics['NONPHYLO']['UNIMPL'] |
    alpha_metrics['PHYLO']['IMPL'] | alpha_metrics['PHYLO']['UNIMPL']
)

plugin.methods.register_function(
    function=q2_boots.alpha_resampled,
    inputs={
        'table': Resampled[FeatureTable[Frequency]],
        'phylogeny': Phylogeny[Rooted],
    },
    parameters={'metric': _alpha_metric},
    outputs={'alpha_diversities': Resampled[SampleData[AlphaDiversity]]},
    input_descriptions={
        'table': 'Feature tables indexed by resampling iteration.',
        'phylogeny': _phylogeny_description,
    },
    parameter_descriptions={
        'metric': 'The alpha diversity metric to compute.',
    },
    output_descriptions={
        'alpha_diversities': 'One alpha diversity vector per iteration.',
    },
    name='Compute alpha diversity for resampled feature tables.',
    description=('Compute the selected alpha diversity metric independently '
                 'for each resampling iteration.'),
)

plugin.pipelines.register_function(
    function=q2_boots.alpha,
    inputs={
        'table': FeatureTable[Frequency] | Resampled[FeatureTable[Frequency]],
        'phylogeny': Phylogeny[Rooted],
    },
    parameters={
        'metric': _alpha_metric,
        'sampling_depth': Int % Range(1, None),
        'n': Int % Range(1, None),
        'replacement': Bool,
        'average_method': _alpha_average_parameters['average_method'],
        'random_seed': Int,
    },
    outputs={'average_alpha_diversity': SampleData[AlphaDiversity]},
    input_descriptions={
        'table': 'A feature table or a bundle of resampled feature tables.',
        'phylogeny': _phylogeny_description,
    },
    parameter_descriptions={
        'metric': 'The alpha diversity metric to compute.',
        'sampling_depth': _sampling_depth_description,
        'n': _n_description,
        'replacement': _replacement_description,
        'average_method': _alpha_average_parameter_descriptions[
            'average_method'
        ],
        'random_seed': _random_seed_description,
    },
    output_descriptions={
        'average_alpha_diversity': _average_alpha_diversity_description,
    },
    name='Perform resampled alpha diversity, returning average result vector.',
    description=('Compute and average per-sample alpha diversity across '
                 'resampling iterations. For a single input feature table, '
                 'provide `sampling_depth`, `n`, and `replacement` to '
                 'generate the resampled tables. A resampled input supplies '
                 'the iterations directly.'),
    examples={
        'Bootstrapped observed features.': _alpha_bootstrap_example,
        'Rarefaction-based observed features.': _alpha_rarefaction_example
    }
)

_beta_average_parameters = {
    'average_method': Str % Choices(['non-metric-mean',
                                     'non-metric-median',
                                     'medoid'])
}

_beta_average_parameter_descriptions = {
    'average_method': 'Method to use for averaging.'
}

plugin.methods.register_function(
    function=q2_boots.beta_average,
    inputs={
        'data': Resampled[DistanceMatrix],
    },
    parameters=_beta_average_parameters,
    outputs={'average_distance_matrix': DistanceMatrix},
    input_descriptions={
        'data': 'Distance matrices indexed by resampling iteration.',
    },
    output_descriptions={
        'average_distance_matrix': 'The average distance matrix.',
    },
    parameter_descriptions=_beta_average_parameter_descriptions,
    name='Average beta diversity distance matrices.',
    description='Compute the average distance matrix across iterations.'
)

_beta_metric = Str % Choices(
    beta_metrics['NONPHYLO']['IMPL'] | beta_metrics['NONPHYLO']['UNIMPL'] |
    beta_metrics['PHYLO']['IMPL'] | beta_metrics['PHYLO']['UNIMPL']
)

_beta_metric_parameters = {
    'metric': _beta_metric,
    'bypass_tips': Bool,
    'pseudocount': Int % Range(1, None),
    'alpha': Float % Range(0, 1, inclusive_end=True),
    'variance_adjusted': Bool,
}

_beta_metric_parameter_descriptions = {
    'metric': 'The beta diversity metric to compute.',
    'bypass_tips': ('Ignore tips of the tree in phylogenetic diversity '
                    'calculations, trading specificity for reduced compute '
                    'time. This has the effect of collapsing the phylogeny, '
                    'and is analogous (in concept) to moving from 99% to 97% '
                    'OTUs.'),
    'pseudocount': ('A pseudocount to handle zeros for compositional '
                    'metrics. This is ignored for other metrics.'),
    'alpha': 'The alpha value used with the generalized UniFrac metric.',
    'variance_adjusted': ('Perform variance adjustment based on Chang et al. '
                          'BMC Bioinformatics (2011) for phylogenetic '
                          'diversity metrics.'),
}

plugin.methods.register_function(
    function=q2_boots.beta_resampled,
    inputs={
        'table': Resampled[FeatureTable[Frequency]],
        'phylogeny': Phylogeny[Rooted],
    },
    parameters=_beta_metric_parameters,
    outputs={'distance_matrices': Resampled[DistanceMatrix]},
    input_descriptions={
        'table': 'Feature tables indexed by resampling iteration.',
        'phylogeny': _phylogeny_description,
    },
    parameter_descriptions=_beta_metric_parameter_descriptions,
    output_descriptions={
        'distance_matrices': 'One distance matrix per iteration.',
    },
    name='Compute beta diversity for resampled feature tables.',
    description=('Compute the selected beta diversity metric independently '
                 'for each resampling iteration.'),
)

plugin.pipelines.register_function(
    function=q2_boots.beta,
    inputs={
        'table': FeatureTable[Frequency] | Resampled[FeatureTable[Frequency]],
        'phylogeny': Phylogeny[Rooted],
    },
    parameters={
        **_beta_metric_parameters,
        'sampling_depth': Int % Range(1, None),
        'n': Int % Range(1, None),
        'replacement': Bool,
        'average_method': _beta_average_parameters['average_method'],
        'random_seed': Int,
    },
    outputs={'average_distance_matrix': DistanceMatrix},
    input_descriptions={
        'table': 'A feature table or a bundle of resampled feature tables.',
        'phylogeny': _phylogeny_description,
    },
    parameter_descriptions={
        **_beta_metric_parameter_descriptions,
        'sampling_depth': _sampling_depth_description,
        'n': _n_description,
        'replacement': _replacement_description,
        'average_method': _beta_average_parameter_descriptions[
            'average_method'
        ],
        'random_seed': _random_seed_description,
    },
    output_descriptions={
        'average_distance_matrix': 'The average distance matrix.',
    },
    name='Perform resampled beta diversity, '
         'returning average distance matrix.',
    description=('Compute and average beta diversity distance matrices '
                 'across resampling iterations. For a single input feature '
                 'table, provide `sampling_depth`, `n`, and `replacement` to '
                 'generate the resampled tables. A resampled input supplies '
                 'the iterations directly.'),
    examples={
        'Bootstrapped Bray-Curtis.': _beta_bootstrap_example,
        'Rarefaction-based Bray-Curtis.': _beta_rarefaction_example
    }
)

plugin.pipelines.register_function(
    function=q2_boots.core_metrics,
    inputs={
        'table': FeatureTable[Frequency],
        'phylogeny': Phylogeny[Rooted],
    },
    parameters={
        'metadata': Metadata,
        'n': Int % Range(1, None),
        'sampling_depth': Int % Range(1, None),
        'alpha_average_method': Str % Choices('mean', 'median'),
        'beta_average_method': Str % Choices('non-metric-mean',
                                             'non-metric-median',
                                             'medoid'),
        'replacement': Bool,
        'pc_dimensions': Int,
        'color_by': Str,
        'random_seed': Int
    },
    outputs=[
        ('resampled_tables', Resampled[FeatureTable[Frequency]]),
        ('alpha_diversities', Collection[SampleData[AlphaDiversity]]),
        ('distance_matrices', Collection[DistanceMatrix]),
        ('pcoas', Collection[PCoAResults]),
        ('emperor_plots', Collection[Visualization]),
        ('scatter_plot', Visualization),
    ],
    input_descriptions={
        'table': _feature_table_description,
        'phylogeny': _phylogeny_description,
    },
    parameter_descriptions={
        'metadata': 'The sample metadata used in generating Emperor plots.',
        'n': _n_description,
        'sampling_depth': _sampling_depth_description,
        'alpha_average_method': 'Method to use for averaging alpha diversity.',
        'beta_average_method': 'Method to use for averaging beta diversity.',
        'replacement': _replacement_description,
        'pc_dimensions': _pc_dimensions_description,
        'color_by': _color_by_description,
        'random_seed': _random_seed_description
    },
    output_descriptions={
        'resampled_tables': 'Feature tables indexed by resampling iteration.',
        'alpha_diversities': 'Average alpha diversity vector for each metric.',
        'distance_matrices': ('Average beta diversity distance matrix for '
                              'each metric.'),
        'pcoas': 'PCoA matrix for each beta diversity metric.',
        'emperor_plots': 'Emperor plot for each beta diversity metric.',
        'scatter_plot': _scatter_plot_description
    },
    name='Perform resampled "core metrics" analysis.',
    description=('Given a single feature table as input, this action '
                 'resamples the feature table `n` times to a total frequency '
                 'of `sampling depth` per sample, and then computes common '
                 'alpha and beta diversity on each resulting `table`. The '
                 'resulting artifacts are then averaged using the method '
                 'specified by `alpha_average_method` and '
                 '`beta_average_method` parameters. The resulting average '
                 'alpha and beta diversity artifacts are returned, along with '
                 'PCoA matrices, Emperor plots, and a 2D scatter plot '
                 'including alpha diversity values and PCoA of all beta '
                 'diversity metrics.\n\nTip: If you\'re running out of memory '
                 'when running this command, dropping features that are '
                 'present in only one or a few samples can dramatically '
                 'reduce the memory usage. This is illustrated in the '
                 'gut-to-soil tutorial.'),
    examples={
        'Bootstrapped core metrics.': _core_metrics_bootstrap_example,
        'Rarefaction-based core metrics.': _core_metrics_rarefaction_example
    }
)

_kmer_sequences = FeatureData[Sequence | RNASequence | ProteinSequence |
                              LinkedSequence]

_kmer_parameters = {
    'kmer_size': Int,
    'tfidf': Bool,
    'max_df': Float % Range(0, 1, inclusive_start=True,
                            inclusive_end=True) | Int,
    'min_df': Float % Range(0, 1, inclusive_start=True,
                            inclusive_end=False) | Int,
    'max_features': Int,
    'norm': Str % Choices(['None', 'l1', 'l2']),
}

_kmer_parameter_descriptions = {
    'kmer_size': 'Length of kmers to generate.',
    'tfidf': 'If True, kmers will be scored using TF-IDF and output '
             'frequencies will be weighted by scores. If False, kmers are '
             'counted without TF-IDF scores.',
    'max_df': 'Ignore kmers found in more sequences than the threshold. '
              'A float specifies a proportion and an integer specifies a '
              'count.',
    'min_df': 'Ignore kmers found in fewer sequences than the threshold. '
              'A float specifies a proportion and an integer specifies a '
              'count.',
    'max_features': 'If supplied, keep at most this many kmers, ranked by '
                    'frequency.',
    'norm': 'Normalization applied to TF-IDF vectors. With l2, the sum of '
            'squared elements is 1. With l1, the sum of absolute values '
            'is 1. Applies only when tfidf=True.',
}

plugin.methods.register_function(
    function=q2_boots.resample_kmers,
    inputs={
        'sequences': _kmer_sequences,
        'table': Resampled[FeatureTable[Frequency]],
    },
    parameters=_kmer_parameters,
    outputs={'kmer_tables': Resampled[FeatureTable[Frequency]]},
    input_descriptions={
        'sequences': 'Input sequences for kmerization.',
        'table': 'Feature tables indexed by resampling iteration.',
    },
    parameter_descriptions=_kmer_parameter_descriptions,
    output_descriptions={
        'kmer_tables': 'One kmer table per resampling iteration.',
    },
    name='Generate kmers for resampled feature tables.',
    description=('Fit the kmer vocabulary and compute kmer frequencies '
                 'independently for each resampling iteration.'),
    citations=[citations['Bokulich2024']],
)

plugin.pipelines.register_function(
    function=q2_boots.kmer_diversity,
    inputs={
        'table': FeatureTable[Frequency],
        'sequences': _kmer_sequences,
    },
    parameters={
        **_kmer_parameters,
        'metadata': Metadata,
        'n': Int % Range(1, None),
        'sampling_depth': Int % Range(1, None),
        'alpha_metrics':
            List[Str % Choices(alpha_metrics['NONPHYLO']['IMPL'] |
                               alpha_metrics['NONPHYLO']['UNIMPL'])],
        'beta_metrics': List[Str % Choices(
                                beta_metrics['NONPHYLO']['IMPL'] |
                                beta_metrics['NONPHYLO']['UNIMPL'])],
        'alpha_average_method': Str % Choices('mean', 'median'),
        'beta_average_method': Str % Choices('non-metric-mean',
                                             'non-metric-median',
                                             'medoid'),
        'replacement': Bool,
        'pc_dimensions': Int,
        'color_by': Str,
        'random_seed': Int
    },
    outputs=[
        ('resampled_tables', Resampled[FeatureTable[Frequency]]),
        ('kmer_tables', Resampled[FeatureTable[Frequency]]),
        ('alpha_diversities', Collection[SampleData[AlphaDiversity]]),
        ('distance_matrices', Collection[DistanceMatrix]),
        ('pcoas', Collection[PCoAResults]),
        ('scatter_plot', Visualization),
    ],
    input_descriptions={'table': _feature_table_description,
                        'sequences': "Input sequences for kmerization."},
    parameter_descriptions={
        **_kmer_parameter_descriptions,
        'metadata': 'The sample metadata used in generating Emperor plots.',
        'n': _n_description,
        'sampling_depth': _sampling_depth_description,
        'alpha_average_method': 'Method to use for averaging alpha diversity.',
        'beta_average_method': 'Method to use for averaging beta diversity.',
        'replacement': _replacement_description,
        'pc_dimensions': _pc_dimensions_description,
        'color_by': _color_by_description,
        'random_seed': _random_seed_description,
    },
    output_descriptions={
        'resampled_tables': 'Feature tables indexed by resampling iteration.',
        'kmer_tables': 'Kmer tables indexed by resampling iteration.',
        'alpha_diversities': 'Average alpha diversity vector for each metric.',
        'distance_matrices': ('Average beta diversity distance matrix for '
                              'each metric.'),
        'pcoas': 'PCoA matrix for each beta diversity metric.',
        'scatter_plot': _scatter_plot_description
    },
    name='Perform resampled "core metrics" analysis on kmerized features.',
    description=('Given a single feature table as input, this action '
                 'resamples the feature table `n` times to a total frequency '
                 'of `sampling_depth` per sample. For each iteration, it '
                 'generates a kmer table from the sequences represented in '
                 'that draw and computes alpha and beta diversity. The '
                 'resulting artifacts are then averaged using the method '
                 'specified by `alpha_average_method` and '
                 '`beta_average_method` parameters. The resulting average '
                 'alpha and beta diversity artifacts are returned, along with '
                 'a scatter plot integrated all alpha diversity metrics and '
                 'the PCoA axes for all beta diversity metrics.'),
    examples={
        'Bootstrapped kmer diversity': _kmer_diversity_bootstrap_example
        },
    citations=[citations['Bokulich2024']]
)
