GS_DIR=/OrthoFinder_out/GENESPACE
SIF=/01_soft/singularity/genespace.sif

singularity exec --cleanenv --bind ${GS_DIR}:/input ${SIF} \
    env GS_CORES=48 \
    env GS_ONEWAY_BLAST=0 \
    env GS_USE_HOGS=0 \
    env GS_REQUIRE_ORTHOLOGUES=1 \
    env GS_SHOW_UNPLACED=0 \
    env GS_REFS=all \
    Rscript /input/run_genespace_of315.R \
    > genespace.log 2>&1
