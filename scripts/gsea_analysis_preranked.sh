#!/bin/bash
#SBATCH --job-name=preranked
#SBATCH --mem=64G
#SBATCH --cpus-per-task=4
#SBATCH --time=08:00:00
#SBATCH --array=1

files_dir="/home/zliu9/zliu9/TDP43/yu_rna/prernk_files"
out_dir="/home/zliu9/zliu9/TDP43/yu_rna/prernk_files/gsea_output"

# Sample settings
high_sig=(
  "iBAT_KO_vs_WT_room"  "iBAT_KOcold_vs_WTcold"
  "iBAT_KOcold_vs_WTroom" "iBAT_KOroom_vs_WTroom"
  "iBAT_WTcold_vs_WTroom" "iBAT_KOcold_vs_KOroom" 
  "iWAT_KO_vs_WT_room" "iWAT_KOcold_vs_KOroom"
  "iWAT_KOcold_vs_WTcold" "iWAT_KOcold_vs_WTroom" 
  "iWAT_KOroom_vs_WTroom" "iWAT_WTcold_vs_WTroom" 
  
)


###############################################
# Analyze HIGH significant gene lists
###############################################
for hs in "${high_sig[@]}"; do
    
    echo "[`date`] Processing high_sig: $hs"
    

    out_subdir_m2="${out_dir}/m2/${hs}"
    out_subdir_m5="${out_dir}/m5/${hs}"
    out_subdir_hallmark="${out_dir}/hallmark/${hs}"

    mkdir -p "$out_subdir_hallmark"
    mkdir -p "$out_subdir_m2"
    mkdir -p "$out_subdir_m5"

    ranked_file="${files_dir}/${hs}.rnk"
    echo "Ranked file: $ranked_file"

    if [[ ! -f "$ranked_file" ]]; then
        echo "ERROR: Ranked file not found: $ranked_file"
        continue
    fi

    #analysis with m2 databse
    /nfs/yangfss2/data/commons/sshe227/Software/GSEA_Linux_4.4.0/gsea-cli.sh GseaPreranked \
        -rnk  "$ranked_file" \
        -gmx  /home/zliu9/zliu9/gmt_mouse/m2.cp.v2026.1.Mm.symbols.gmt \
        -collapse false \
        -nperm 1000 \
        -rnd_seed 12345 \
        -make_sets true \
        -plot_top_x 300 \
        -out  "$out_subdir_m2"
    
    #analysis with hallmark database
    /nfs/yangfss2/data/commons/sshe227/Software/GSEA_Linux_4.4.0/gsea-cli.sh GseaPreranked \
        -rnk  "$ranked_file" \
        -gmx  /home/zliu9/zliu9/gmt_mouse/mh.all.v2026.1.Mm.symbols.gmt \
        -collapse false \
        -nperm 1000 \
        -rnd_seed 12345 \
        -make_sets true \
        -plot_top_x 300 \
        -out  "$out_subdir_hallmark"

    #analysis with GO database
    /nfs/yangfss2/data/commons/sshe227/Software/GSEA_Linux_4.4.0/gsea-cli.sh GseaPreranked \
        -rnk  "$ranked_file" \
        -gmx  /home/zliu9/zliu9/gmt_mouse/m5.go.v2026.1.Mm.symbols.gmt \
        -collapse false \
        -nperm 1000 \
        -rnd_seed 12345 \
        -make_sets true \
        -plot_top_x 300 \
        -out  "$out_subdir_m5"


    echo "Completed: $hs "
done


echo "All analyses completed"