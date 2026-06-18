#!/bin/bash
set -e

CATEGORY="Asymptomatic"
TNF="9"
REF="TNF_Ref_${TNF}.fasta"             
OUTFILE="Alignments/${CATEGORY}_combined_${TNF}_alignment.fa" 
INPUT_DIR="${CATEGORY}_Data_TNF/${CATEGORY}_Consensus_${TNF}" 


# Check reference exists
if [ ! -f "$REF" ]; then
  echo "Reference file $REF not found!"
  exit 1
fi

TMPALL=$(mktemp)

# Add the reference first (keep its original header)
cat "$REF" > "$TMPALL"
echo "" >> "$TMPALL"

# Loop through .fa files and rename headers to match filenames
for f in "$INPUT_DIR"/*.fa; do
  # Skip the reference itself
  [ "$f" == "$REF" ] && continue

  BASENAME=$(basename "$f" .fa)

  echo "Adding $BASENAME ..."

  if ! grep -q "^>" "$f"; then
    echo "Warning: $f has no FASTA header — skipping."
    continue
  fi

  echo "" >> "$TMPALL"

  # Replace any existing header (first line starting with '>') with filename
  awk -v name="$BASENAME" '
    /^>/ {print ">" name; next}  # replace header
    {print}                      # keep sequence lines
  ' "$f" >> "$TMPALL"
done

echo "Running MAFFT..."
mafft --auto "$TMPALL" > "$OUTFILE"

rm "$TMPALL"
echo "✅ Combined multiple alignment written to $OUTFILE"



# # Check reference exists
# if [ ! -f "$REF" ]; then
#   echo "Reference file $REF not found!"
#   exit 1
# fi

# TMPALL=$(mktemp)

# # Add the reference first (keep its original header)
# cat "$REF" > "$TMPALL"
# echo "" >> "$TMPALL"

# # Loop through .fa files and keep original headers
# for f in "$INPUT_DIR"/*.fa; do
#   # Skip the reference itself
#   [ "$f" == "$REF" ] && continue

#   BASENAME=$(basename "$f" .fa)

#   echo "Adding $BASENAME ..."

#   if ! grep -q "^>" "$f"; then
#     echo "Warning: $f has no FASTA header — skipping."
#     continue
#   fi

#   echo "" >> "$TMPALL"
  
#   cat "$f" >> "$TMPALL"
# done

# echo "Running MAFFT..."
# mafft --auto "$TMPALL" > "$OUTFILE"

# rm "$TMPALL"
# echo "✅ Combined multiple alignment written to $OUTFILE"