rule get_geno_PCs:
    input:
        plinkFiles = expand("results/final_geno_pruned.{ext}", ext=["bim", "bed", "fam"]) 
    output:
        genoPCs = expand("results/final_geno_PCA.{ext}", ext=["nosex", "eigenval", "eigenvec", "log"])
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    shell:
        "plink --bfile results/final_geno_pruned --pca --out results/final_geno_PCA"   

rule get_final_cov:
    input: 
        genoPCs = "results/final_geno_PCA.eigenvec",
        finalMeta = "results/RNAmeta_genoOverlap.csv"
    output:
        env_only="results/GEMMA_env.txt",
        int_cov="results/GEMMA_cov_int.tsv",
        full_cov="results/GEMMA_cov_all.tsv"
    params:
        genoPCnum = config["GENO_PCnum"]
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    script:
        "../scripts/getFinalCovs.R"

rule get_SNP_loc:
    input:
        finalSNPs = "results/final_geno.bim"
    output:
        SNPloc = "results/SNPloc.bed"
    shell:
        """awk -v OFS="\t" '{{print "chr"$1,$4-1,$4,$2}}' {input.finalSNPs} > {output.SNPloc}"""

rule get_LOCO_GRMs:
    input:
        finalBim = "results/final_geno_pruned.bim",
        finalBed = "results/final_geno_pruned.bed",
        finalFam = "results/final_geno_pruned.fam"
    output:
        chrExclBim = temp("results/final_geno_nochr{chromosome}.bim"),
        chrExclBed = temp("results/final_geno_nochr{chromosome}.bed"),
        chrExclFam = temp("results/final_geno_nochr{chromosome}.fam"),
        LOCOgrms = "results/nochr{chromosome}_GRM.sXX.txt"
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    shell:
        r"""
        set -euo pipefail
        plink --bfile results/final_geno_pruned --not-chr {wildcards.chromosome} --make-bed --out results/final_geno_nochr{wildcards.chromosome}
        awk -F ' ' '{{if($6 == -9) {{$6 = 1}}; print $0}}' results/final_geno_nochr{wildcards.chromosome}.fam > results/final_geno_nochr{wildcards.chromosome}_tmp && mv results/final_geno_nochr{wildcards.chromosome}_tmp results/final_geno_nochr{wildcards.chromosome}.fam
        gemma -bfile results/final_geno_nochr{wildcards.chromosome} -gk 2 -o nochr{wildcards.chromosome}_GRM -outdir results
        """