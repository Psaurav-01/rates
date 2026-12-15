"""Rebuild every result and figure from the committed data snapshot.

About 5 minutes on 4 cores. Stage 2 reuses the saved daily fits in
results/stage2_*_params.csv; delete them to refit from scratch (about 8 more minutes).
"""
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = [("stage1_bootstrap.py", "stage1_console_output.txt"),
        ("stage1_short_end.py", "stage1_short_end_console.txt"),
        ("stage2_nelson_siegel.py", "stage2_console_output.txt"),
        ("stage3_pca.py", "stage3_console_output.txt"),
        ("stage4_risk_hedging.py", "stage4_console_output.txt"),
        ("stage5_hull_white.py", "stage5_console_output.txt")]
for script, log in RUNS:
    print(f"\n===== {script} =====", flush=True)
    out = subprocess.run([sys.executable, str(HERE / script)], cwd=HERE, check=True,
                         capture_output=True, text=True).stdout
    print(out)
    (HERE.parent / "results" / log).write_text(out)
