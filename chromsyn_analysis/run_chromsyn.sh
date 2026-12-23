#!/usr/bin/env bash
set -euo pipefail

ROOT="/Users/nc3/Documents/NP_colonisation/genomes/NP_AMR_analysis/chromsyn_analysis"
BIN="${ROOT}/bin/chromsyn.R"

Rscript "${BIN}" \
  runpath="${ROOT}/Mcat" \
  sequences="${ROOT}/Mcat/sequences.fofn" \
  regdata="${ROOT}/Mcat/regdata.tsv" \
  ft="${ROOT}/Mcat/ft.fofn" \
  invdata="${ROOT}/Mcat/invdata.tsv" \
  busco="" \
  orient=none \
  seqsort=none \
  align=left \
  chromfill=Col \
  minregion=2000 \
  ticks=200000 \
  scale=Mb \
  labels=FALSE \
  ygap=4 \
  ypad=0.05 \
  opacity=0.26 \
  invopacity=0.72 \
  ftsize=1.3 \
  namesize=0.85 \
  pdfwidth=17 \
  pdfheight=8.2 \
  plotdir="${ROOT}/Mcat/" \
  basefile="Mcat_ONT_chromsyn" \
  plottitle='expr:bolditalic("Moraxella catarrhalis")*bold(" whole-chromosome synteny (9 ONT genomes)")' \
  plotsubtitle='expr:"Rotated to "*italic("dnaA")*" (+); blue chromosome segments inverted relative to consensus (PCV-C-0760-2); purple: Atypical 1, green: Seroresistant, gold: Serosensitive"'

Rscript "${BIN}" \
  runpath="${ROOT}/Hflu" \
  sequences="${ROOT}/Hflu/sequences.fofn" \
  regdata="${ROOT}/Hflu/regdata.tsv" \
  ft="${ROOT}/Hflu/ft.fofn" \
  invdata="${ROOT}/Hflu/invdata.tsv" \
  loci="${ROOT}/Hflu/loci.tsv" \
  busco="" \
  orient=none \
  seqsort=none \
  align=left \
  chromfill=Col \
  minregion=2000 \
  ticks=200000 \
  scale=Mb \
  labels=FALSE \
  ygap=3.5 \
  ypad=0.05 \
  opacity=0.26 \
  invopacity=0.72 \
  ftsize=1.1 \
  namesize=0.78 \
  pdfwidth=18 \
  pdfheight=14.5 \
  plotdir="${ROOT}/Hflu/" \
  basefile="Hflu_ONT_chromsyn" \
  plottitle='expr:bolditalic("Haemophilus influenzae")*bold(" whole-chromosome synteny (22 Division I ONT genomes)")' \
  plotsubtitle='expr:"Rotated to "*italic("dnaA")*" (+), ordered by core-genome phylogeny; blue chromosome segments inverted relative to consensus (PCV-C-1482-2)"'
