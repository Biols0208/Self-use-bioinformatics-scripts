#!/usr/bin/env bash

set -euo pipefail
shopt -s nullglob

# ============================================================
# Usage:
# bash prepare_genespace_of315.sh \
#     /path/to/OrthoFinder/Results_XXX \
#     /path/to/GENESPACE
# ============================================================

if [[ $# -ne 2 ]]; then
    echo "Usage: $0 <OrthoFinder_Results> <GENESPACE_WD>"
    exit 1
fi

OF=$(realpath "$1")
GS=$(realpath "$2")

WORK="${OF}/WorkingDirectory"
RES="${GS}/results"

echo "========================================"
echo "Prepare GENESPACE from OrthoFinder 3.1.5"
echo "========================================"
echo "OrthoFinder: ${OF}"
echo "GENESPACE:   ${GS}"
echo "Output:      ${RES}"

# ------------------------------------------------------------
# 1. Check required input files
# ------------------------------------------------------------

required_files=(
    "${WORK}/SpeciesIDs.txt"
    "${WORK}/SequenceIDs.txt"
    "${OF}/Orthogroups/Orthogroups.tsv"
)

for f in "${required_files[@]}"; do
    if [[ ! -s "${f}" ]]; then
        echo "ERROR: Missing or empty file: ${f}"
        exit 1
    fi
done

if [[ ! -d "${GS}/bed" || ! -d "${GS}/peptide" ]]; then
    echo "ERROR: Missing bed/ or peptide/ directory"
    exit 1
fi

# ------------------------------------------------------------
# 2. Avoid mixing old and new results
# ------------------------------------------------------------

for d in results syntenicHits pangenes; do
    if [[ -d "${GS}/${d}" ]]; then
        if [[ -n "$(find "${GS}/${d}" -mindepth 1 -print -quit)" ]]; then
            echo "ERROR: Existing non-empty directory: ${GS}/${d}"
            echo "Please use a clean GENESPACE working directory."
            exit 1
        fi
    fi
done

# ------------------------------------------------------------
# 3. Read OrthoFinder species numbers
# ------------------------------------------------------------

mapfile -t species_nums < <(
    awk -F ':' '
        $1 ~ /^[0-9]+$/ {
            print $1
        }
    ' "${WORK}/SpeciesIDs.txt"
)

N=${#species_nums[@]}

if [[ "${N}" -lt 2 ]]; then
    echo "ERROR: Fewer than two species detected."
    exit 1
fi

echo "Number of species: ${N}"
echo "Expected reciprocal BLAST files: $((N * N))"

# ------------------------------------------------------------
# 4. Check all reciprocal BLAST files
# ------------------------------------------------------------

missing=0

for i in "${species_nums[@]}"; do
    for j in "${species_nums[@]}"; do

        f="${WORK}/Blast${i}_${j}.txt.gz"

        if [[ ! -s "${f}" ]]; then
            echo "MISSING: ${f}"
            missing=$((missing + 1))
        fi

    done
done

if [[ "${missing}" -gt 0 ]]; then
    echo "ERROR: ${missing} BLAST files missing or empty."
    exit 1
fi

echo "BLAST file check: PASS"

# ------------------------------------------------------------
# 5. Create results directory
# ------------------------------------------------------------

mkdir -p "${RES}"

# ------------------------------------------------------------
# 6. Copy ID dictionaries
# ------------------------------------------------------------

cp "${WORK}/SpeciesIDs.txt" "${RES}/"
cp "${WORK}/SequenceIDs.txt" "${RES}/"

# ------------------------------------------------------------
# 7. Copy root-level orthogroups
# ------------------------------------------------------------

cp "${OF}/Orthogroups/Orthogroups.tsv" \
   "${RES}/Orthogroups.tsv"

# ------------------------------------------------------------
# 8. Copy species tree if available
# ------------------------------------------------------------

if [[ -s "${OF}/Species_Tree/SpeciesTree_rooted.txt" ]]; then

    cp "${OF}/Species_Tree/SpeciesTree_rooted.txt" \
       "${RES}/SpeciesTree_rooted.txt"

else

    echo "WARNING: Rooted species tree not found."

fi

# ------------------------------------------------------------
# 9. Copy BLAST files
# ------------------------------------------------------------

echo "Copying BLAST files..."

for i in "${species_nums[@]}"; do
    for j in "${species_nums[@]}"; do

        cp "${WORK}/Blast${i}_${j}.txt.gz" \
           "${RES}/"

    done
done

# ------------------------------------------------------------
# 10. Copy pairwise orthologue files
# ------------------------------------------------------------

orthologue_count=0

for f in "${OF}"/Orthologues/Orthologues_*/*__v__*.tsv; do

    cp "${f}" "${RES}/"

    orthologue_count=$((orthologue_count + 1))

done

# ------------------------------------------------------------
# 11. Report
# ------------------------------------------------------------

echo
echo "========================================"
echo "Preparation complete"
echo "========================================"

echo "Species: ${N}"
echo "BLAST files: $((N * N))"
echo "Orthologue files: ${orthologue_count}"

echo
echo "Orthogroups header:"
head -n 1 "${RES}/Orthogroups.tsv"

echo
echo "Species IDs:"
cat "${RES}/SpeciesIDs.txt"

echo
echo "Results directory size:"
du -sh "${RES}"

echo
echo "Use the following GENESPACE parameters:"
echo "  useHOGs = FALSE"
echo "  orthofinderInBlk = FALSE"
echo "  onewayBlast = FALSE"
