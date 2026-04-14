"""pygenehunter — Python interface to GeneHunter for genetic linkage analysis."""

from ._types import Marker, DiseaseModel, GeneticMap
from ._formats import (
    read_locus_file,
    write_locus_file,
    read_pedigree_file,
    write_pedigree_file,
    cm_to_theta,
    theta_to_cm,
)
from ._engine import gh_find, gh_run
from .scan import (
    gh_scan,
    gh_single_point,
    gh_haplotypes,
    gh_simulate_null,
    ScanResult,
)
from .tdt import gh_tdt, gh_pexcess, TdtResult
from .qtl import (
    gh_haseman_elston,
    gh_variance_components,
    gh_nonparametric_qtl,
    gh_ml_variance,
    gh_no_dom_var,
    HeResult,
    VcResult,
    NpQtlResult,
    MlVarResult,
)
from .sibpair import (
    gh_estimate,
    gh_exclude,
    gh_dump_ibd,
    EstimateResult,
    ExcludeResult,
    IbdResult,
)
from .hmm import gh_hmm, gh_ibd_states, gh_decode_iv, gh_genotype_probs, HmmResult
from .haploid_hmm import gh_haploid_hmm, gh_simulate_cross, HaploidHmmResult
from .plotting import plot_scan, plot_hmm, plot_haploid_hmm
from .converters import (
    plink_bed_to_linkage,
    plink_ped_to_linkage,
    vcf_to_linkage,
)

__version__ = "0.1.0"
