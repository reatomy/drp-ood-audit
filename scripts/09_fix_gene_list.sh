#!/usr/bin/env bash
# DEPRECATED -- this approach cannot work. Use 11_fix_hparams_genelist.py.
#
# This script rewrote meta/gene_lists/landmark_genes.csv. That file is data:
# drevalpy re-downloads the whole meta directory on essentially every dataset
# load, and BOTH published archives (Zenodo for the real datasets, nf-core
# test-datasets for TOY) ship a 13-gene landmark_genes.csv. So the edit is
# reverted seconds into the next run, every time. Verified 2026-11-23: a
# GDSC2 load re-downloads meta and the file is 13 genes again afterwards.
#
# The name the models read lives in drevalpy/models/*/hyperparameters.yaml,
# inside site-packages, which is never re-downloaded. That is the thing to
# change.
cat <<'MSG'
09_fix_gene_list.sh 는 폐기됐다 — 이 방식은 작동할 수 없다.

meta/gene_lists/landmark_genes.csv 는 데이터 파일이고, drevalpy 가 데이터셋을
로드할 때마다 meta 전체를 재다운로드한다. 배포되는 두 아카이브 모두 13개짜리를
담고 있어서, 고쳐도 다음 실행 시작 몇 초 만에 되돌려진다.

대신 이것을 실행하라:

    python ~/drp/scripts/11_fix_hparams_genelist.py

원본 스크립트는 09_fix_gene_list.sh.deprecated 로 남겨두었다.
MSG
exit 1
