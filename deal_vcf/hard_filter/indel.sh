
vcf=ZD.indel.raw.vcf.gz
cpu=48

    python3 auto_variant_filter.py \
    --vcf "${vcf}" \
    --type INDEL \
    --threads ${cpu} \
    --min-dp 5 \
    --min-gq 20 \
    --max-sites 100000 \
    --min-retain 0.90 \
    --min-gain 0.002 \
    --gain-fraction 0.95 \
    --seed 42 \
    --out Variant_QC_INDEL
