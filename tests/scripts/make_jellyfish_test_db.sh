#!/usr/bin/env bash

input_fasta="${1}"
output_jf_db="${2}"

jellyfish count \
-m 50 \
-s 100M \
-t 8 \
-C \
-o "${output_jf_db}" \
"${input_fasta}"
