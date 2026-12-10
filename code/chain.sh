#!/bin/bash
# remaining catalogue work, one job at a time: vet leftover groups, trawl + vet the small remaining fields, then the deep slow pass
./code/runvet.sh 1 > logs/chain_vet1.log 2>&1
./code/runall.sh lists/groups_gen2.txt 1 > logs/chain_trawl.log 2>&1
./code/runvet.sh 1 > logs/chain_vet2.log 2>&1
./code/runvet_deep.sh 1 > logs/chain_deep.log 2>&1
./py code/vetsum.py > logs/chain_vetsum.log 2>&1
echo CHAINDONE
