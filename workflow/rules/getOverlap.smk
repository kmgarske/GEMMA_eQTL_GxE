import json
import os
from pathlib import Path
from snakemake.exceptions import WorkflowError


##########
## Where the genotype-derived files live
##########

def _rna_sample_ids_md5():
    """md5 of the sorted sampleIDs (column 1) in RNAmetadata: the only part of the metadata
    the genotype-derived files depend on, so covariate edits don't invalidate a shared build."""
    import hashlib
    with open( config["RNAmetadata"]) as handle:
        handle.readline()
        ids = sorted( line.split( ",", 1)[0].strip() for line in handle if line.strip())
    return hashlib.md5( "\n".join( ids).encode()).hexdigest()


def _geno_settings():
    """Config values that determine the genotype-derived files (filtered pfile, SNPloc, PCs,
    LOCO GRMs, hard-call bed). Recorded by the shared build and checked by runs that reuse it."""
    return {
        "inputPfile": str( config["inputPfile"]),
        "RNAsampleIDs_md5": _rna_sample_ids_md5(),
        "MAF": config["MAF"],
        "geno": config["geno"],
        "mind": config["mind"],
        "highLDregions": str( config.get( "highLDregions") or ""),
        "hardCallThreshold": config["hardCallThreshold"],
        "nGenoPCsComputed": max( 10, int( config["GENO_PCnum"])),
    }


# sharedGenoDir: run directory of a separate `snakemake shared_geno` run. When set, this run
# reads the filtered pfile, SNPloc.bed, PCA, LOCO GRMs and hard-call bed from
# <sharedGenoDir>/results/ instead of building its own; only the expression-dependent steps
# (order_exp, get_final_cov) and the per-gene GEMMA jobs run here.
SHARED_GENO_DIR = str( config.get( "sharedGenoDir") or "")
if SHARED_GENO_DIR:
    GENO_DIR = os.path.join( os.path.abspath( SHARED_GENO_DIR), "results")
    _settings_file = Path( GENO_DIR, "genoSettings.json")
    if not _settings_file.is_file():
        raise WorkflowError(
            f"sharedGenoDir is set but {_settings_file} doesn't exist. Build the shared files first "
            f"with `snakemake shared_geno -d {SHARED_GENO_DIR} ...` (see README) and let it finish."
        )
    _shared_settings = json.loads( _settings_file.read_text())
    _diffs = [f"{key}: shared build used {_shared_settings.get( key)!r}, this config has {value!r}"
              for key, value in _geno_settings().items() if _shared_settings.get( key) != value]
    if _diffs:
        raise WorkflowError(
            f"This config doesn't match the shared genotype files in {GENO_DIR}:\n  "
            + "\n  ".join( _diffs)
            + "\nRebuild shared_geno with these settings, or unset sharedGenoDir."
        )
else:
    GENO_DIR = "results"


def _plink_mem( wildcards, resources):
    """Memory (MB) for plink2's --memory: ~80% of the job's allocation, so plink2 doesn't
    try to reserve half of the node's RAM (its default) and get killed by the cgroup.
    Falls back to 8000 MB (the profile's default) when no mem_mb resource is set."""
    mem_mb = getattr( resources, "mem_mb", None) or 8000
    return max( 1000, int( mem_mb * 0.8))


rule get_geno_RNA_overlap:
    input:
        genoIDs = config["inputPfile"] + ".psam",
        RNAmeta = config["RNAmetadata"]
    output:
        keepFile = "results/IDs_keep.tsv"
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    # one-column #IID file: plink2 reads a two-column --keep file as FID/IID and the
    # pfile has no FID column, so a two-column file would match nobody
    shell:
        r"""
        set -euo pipefail
        awk 'FNR == NR {{ split( $0, f, ","); if ( FNR > 1) rna[f[1]] = 1; next }}
             FNR == 1 && /^#/ {{ for ( i = 1; i <= NF; i++) if ( $i == "IID" || $i == "#IID") col = i; next }}
             ( $col in rna) {{ print $col }}' {input.RNAmeta} {input.genoIDs} > {output.keepFile}.tmp
        {{ echo "#IID"; cat {output.keepFile}.tmp; }} > {output.keepFile}
        rm {output.keepFile}.tmp
        if [ $(wc -l < {output.keepFile}) -le 1 ]; then
            echo "No RNA metadata sampleIDs match IIDs in {input.genoIDs}" >&2
            exit 1
        fi
        """

def _high_ld_exclude():
    """plink2 flag excluding the high-LD regions BED (0-based) from LD pruning, and so from
    the pruned set used for the PCA and LOCO GRMs; empty if highLDregions isn't set."""
    path = config.get( "highLDregions")
    return f"--exclude bed0 {path}" if path else ""


rule convert_to_plink:
    input:
        keepFile = "results/IDs_keep.tsv",
        highLD = config["highLDregions"] if config.get( "highLDregions") else []
    output:
        plinkFiles = expand("results/final_geno.{ext}", ext=["pgen", "pvar", "psam"]),
        prunedPlink = expand("results/final_geno_pruned.{ext}", ext=["pgen", "pvar", "psam"])
    params:
        pfile = config["inputPfile"],
        geno = config["geno"],
        mind = config["mind"],
        MAF = config["MAF"],
        highLDexclude = _high_ld_exclude(),
        plinkMem = _plink_mem
    threads: 2
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    # --geno/--mind use the 'dosage' modifier: otherwise every imputed genotype without a
    # hard call (dosage > 0.1 from an integer) counts as missing.
    # --no-psam-pheno drops the release .psam's phenotype columns so they can't end up in .fam col 6.
    # High-LD regions are excluded before pruning, so they're absent from final_geno_pruned (PCA, GRMs)
    # but kept in final_geno (the association tests).
    shell:
        r"""
        set -euo pipefail
        plink2 --pfile {params.pfile} --keep {input.keepFile} --no-psam-pheno --geno {params.geno} dosage --mind {params.mind} dosage --maf {params.MAF} --make-pgen --threads {threads} --memory {params.plinkMem} --out results/final_geno
        plink2 --pfile results/final_geno {params.highLDexclude} --indep-pairwise 1000kb 0.2 --threads {threads} --memory {params.plinkMem} --out results/final_geno_prune
        plink2 --pfile results/final_geno --extract results/final_geno_prune.prune.in --make-pgen --threads {threads} --memory {params.plinkMem} --out results/final_geno_pruned
        """

rule make_hardcall_bed:
    input:
        plinkFiles = expand("results/final_geno.{ext}", ext=["pgen", "pvar", "psam"])
    output:
        bedFiles = expand("results/final_geno.{ext}", ext=["bed", "bim", "fam"])
    params:
        hardCallThresh = config["hardCallThreshold"],
        plinkMem = _plink_mem
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    shell:
        r"""
        set -euo pipefail
        plink2 --pfile results/final_geno --hard-call-threshold {params.hardCallThresh} --make-bed --threads {threads} --memory {params.plinkMem} --out results/final_geno_hardcall
        mv results/final_geno_hardcall.bed results/final_geno.bed
        mv results/final_geno_hardcall.bim results/final_geno.bim
        mv results/final_geno_hardcall.fam results/final_geno.fam
        mv results/final_geno_hardcall.log results/final_geno_hardcall_bed.log
        """

localrules: record_geno_settings

rule record_geno_settings:
    output:
        settings = "results/genoSettings.json"
    params:
        settings = _geno_settings()
    run:
        Path( output.settings).write_text( json.dumps( params.settings, indent = 2, sort_keys = True) + "\n")

rule order_exp:
    input:
        genoIDs = f"{GENO_DIR}/final_geno.psam",
        exp = config["RNAseqData"],
        RNAmeta = config["RNAmetadata"]
    output:
        finalExp = "results/geneExp_genoOverlap.tsv",
        finalMeta = "results/RNAmeta_genoOverlap.csv"
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    script:
        "../scripts/orderExp_byGeno.R"
