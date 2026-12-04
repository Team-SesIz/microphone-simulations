"""Tur 2 Bağımsız Doğrulayıcı Ana Yürütücüsü (`layout_search/verifier/verify_all.py`, `@verifier-2`).

Kullanım:
    .venv/bin/python layout_search/verifier/verify_all.py            # Aşama 1 tam bağımsız denetim
    .venv/bin/python layout_search/verifier/verify_all.py --phase2   # Aşama 1 + Aşama 2 (configs/ ve candidates.json dahil)
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from layout_search.verifier.audit_pdfs import run_pdf_audit  # noqa: E402
from layout_search.verifier.audit_stats import run_stats_audit  # noqa: E402
from layout_search.verifier.recompute_geom_psf import run_recompute_audit  # noqa: E402

LOGS_DIR = REPO_ROOT / "layout_search" / "verifier" / "logs"


def main() -> int:
    parser = argparse.ArgumentParser(description="Tur 2 Bağımsız Doğrulayıcı (@verifier-2)")
    parser.add_argument("--phase2", action="store_true", help="layout_search/configs/*.json ve candidates.json denetimini dahil et")
    args = parser.parse_args()

    LOGS_DIR.mkdir(parents=True, exist_ok=True)

    ok_recomp, txt_recomp, sum_recomp = run_recompute_audit(include_phase2=args.phase2)
    (LOGS_DIR / "independent_recompute.log").write_text(txt_recomp, encoding="utf-8")
    print(f"[1/3] independent_recompute.log yazıldı -> pass={ok_recomp} ({sum_recomp['n_pass']}/{sum_recomp['n_total']})")

    ok_stats, txt_stats, sum_stats = run_stats_audit()
    (LOGS_DIR / "stats_audit.log").write_text(txt_stats, encoding="utf-8")
    print(
        f"[2/3] stats_audit.log yazıldı           -> pass={ok_stats} "
        f"(hard_errors={sum_stats['hard_error_count']}, claim_warnings={sum_stats['claim_warning_count']})"
    )

    ok_pdf, txt_pdf, sum_pdf = run_pdf_audit()
    (LOGS_DIR / "pdf_audit.log").write_text(txt_pdf, encoding="utf-8")
    print(f"[3/3] pdf_audit.log yazıldı             -> pass={ok_pdf} ({sum_pdf['n_pdfs']} PDF)")

    return 0 if (ok_recomp and ok_stats and ok_pdf) else 1


if __name__ == "__main__":
    raise SystemExit(main())
