#!/usr/bin/env python3
"""
Compatibilidad hacia atrás para el cribado masivo DTI.

Este wrapper conserva el nombre histórico del script, pero delega al
predictor nuevo basado en XGBoost + ESM-2 650M.
"""

from dti_predictor import main


if __name__ == "__main__":
    raise SystemExit(main())
