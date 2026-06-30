rule get_geno_RNA_overlap:
    input: 
        genoIDs = config["inputBfile"] + ".fam",
        RNAmeta = config["RNAmetadata"]
    output:
        keepFile = "results/IDs_keep.tsv"
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    shell:
        """awk -F ',' '{{print $1}}' {input.RNAmeta} | fgrep -w -f - {input.genoIDs} | awk '{{print $1"\t"$2}}' > {output.keepFile}"""

rule convert_to_plink:
    input: 
        keepFile = "results/IDs_keep.tsv"
    output:
        plinkFiles = expand("results/final_geno.{ext}", ext=["bim", "bed", "fam"]),
        prunedPlink = expand("results/final_geno_pruned.{ext}", ext=["bim", "bed", "fam"])
    params:
        bfile = config["inputBfile"],
        geno = config["geno"],
        mind = config["mind"],
        MAF = config["MAF"]
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    shell:
        r"""
        plink --bfile {params.bfile} --recode --make-bed --keep-allele-order --keep {input.keepFile} --geno {params.geno} --mind {params.mind} --maf {params.MAF} --out results/final_geno
        plink -bfile results/final_geno --indep-pairwise 50 5 0.2 -out results/final_geno_prune
        plink -bfile results/final_geno --extract results/final_geno_prune.prune.in --make-bed --out results/final_geno_pruned
        """

rule order_exp:
    input:
        genoIDs = "results/final_geno.fam",
        exp = config["RNAseqData"],
        RNAmeta = config["RNAmetadata"]
    output:
        finalExp = "results/geneExp_genoOverlap.tsv",
        finalMeta = "results/RNAmeta_genoOverlap.csv"
    conda:
        "../envs/allEnv_GEMMA_withVersions.yml"
    script:
        "../scripts/orderExp_byGeno.R"