from pathlib import Path
import shlex
import shutil
import subprocess
from snakemake.exceptions import WorkflowError

def _gemma_executable():
    path = config.get("GEMMApath")
    if not path:
        path = "gemma"
    return shlex.quote(str(path))

rule run_gene_gemma_batch:
    group: "gene_batch"
    input:
        gene_loc=config["geneLoc"],
        snp_loc="results/SNPloc.bed",
        expr_table="results/geneExp_genoOverlap.tsv",
        final_fam="results/final_geno.fam",
        final_bed="results/final_geno.bed",
        final_bim="results/final_geno.bim",
        env_only="results/GEMMA_env.txt",
        int_cov="results/GEMMA_cov_int.tsv",
        full_cov="results/GEMMA_cov_all.tsv",
        LOCOgrms=expand("results/nochr{chr}_GRM.sXX.txt", chr=chromosomes)
    output:
        snps="results/{gene}/SNPs.txt",
        fam=temp("results/{gene}/{gene}.fam"),
        bed=temp("results/{gene}/{gene}.bed"),
        bim=temp("results/{gene}/{gene}.bim"),
        int_assoc="results/{gene}/{gene}_interaction.assoc.txt",
        assoc="results/{gene}/{gene}.assoc.txt",
        log="results/{gene}/{gene}.log.txt",
    conda: "../envs/allEnv_GEMMA_withVersions.yml"
    run:
        from pathlib import Path
        import shutil
        import subprocess

        gene_dir = Path(f"results/{wildcards.gene}")
        gene_dir.mkdir(parents=True, exist_ok=True)

        shell(
            r"""
            set -euo pipefail
            : > {output.snps}
            if grep -w {wildcards.gene} {input.gene_loc} | \
                awk -v OFS='\t' '{{print $1,$2-1000000,$3+1000000,$4}}' | \
                awk -v OFS='\t' '{{if ($2<0) $2=0; print}}' | \
                intersectBed -wo -a {input.snp_loc} -b - | \
                cut -f4 > {output.snps}; then
                true
            else
                true
            fi
            """
        )

        cmd = (
            f"grep -w {wildcards.gene} {input.expr_table}"
            " | cut -f2- | tr '\\t' '\\n'"
            f" | paste {input.final_fam} - -d' '"
            " | cut -f1-5,7 -d ' '"
        )
        try:
            fam_content = subprocess.check_output(cmd, shell=True, text=True)
        except subprocess.CalledProcessError as exc:
            raise WorkflowError(
                f"Failed to extract {wildcards.gene} from {input.expr_table} (exit {exc.returncode})."
            ) from exc
        Path(output.fam).write_text(fam_content)
        shutil.copy2(input.final_bed, output.bed)
        shutil.copy2(input.final_bim, output.bim)

        snp_file = Path( output.snps)
        if not snp_file.exists() or snp_file.stat().st_size == 0:
            Path( output.assoc).write_text( "")
            Path( output.int_assoc).write_text( "")
            Path( output.log).write_text( f"No SNPs available for {wildcards.gene}; GEMMA skipped.\n")
            return

        gemma_bin = _gemma_executable()
        shell(
            r"""
            set -euo pipefail
            thisChr=$(sed -n '1p' {output.snps} | awk -F ':' '{{print $1}}')
            {gemma_bin} \
                -bfile results/{wildcards.gene}/{wildcards.gene} \
                -k results/nochr${{thisChr}}_GRM.sXX.txt \
                -c {input.int_cov} \
                -snps {output.snps} \
                -gxe {input.env_only} \
                -miss 1.0 -lmm 4 \
                -outdir results/{wildcards.gene} \
                -o {wildcards.gene}_interaction

            {gemma_bin} \
                -bfile results/{wildcards.gene}/{wildcards.gene} \
                -k results/nochr${{thisChr}}_GRM.sXX.txt \
                -c {input.full_cov} \
                -snps {output.snps} \
                -miss 1.0 -lmm 4 \
                -outdir results/{wildcards.gene} \
                -o {wildcards.gene}
            """,
            gemma_bin=gemma_bin,
        )
