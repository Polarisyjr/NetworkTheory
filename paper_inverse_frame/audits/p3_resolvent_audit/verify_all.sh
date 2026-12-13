#!/usr/bin/env bash
set -euo pipefail
echo "=== 1. Running P3 Standalone Red-Team Audit Suite ==="
/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python -B /mnt/raid0/Jirong/icml/TCS_Network/p3_resolvent_audit/run_p3_redteam_audit.py
echo "=== 2. Running Freebie F8 Planar Deletion Oracle & General-Graph Barrier Check ==="
/mnt/raid0/Jirong/icml/dcrsi-venv/bin/python -B /mnt/raid0/Jirong/icml/TCS_Network/p3_resolvent_audit/test_f8_planar_deletion_and_barrier.py
