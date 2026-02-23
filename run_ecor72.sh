#!/bin/bash
# run_ecor72.sh – launch the full ECOR72 pipeline with logging
TIMESTAMP=$(date +%Y%m%d_%H%M%S)
export TIMESTAMP
docker compose run --rm -e TIMESTAMP factory