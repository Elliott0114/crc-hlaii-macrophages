"""Locations set explicitly by the command-line runner."""
from pathlib import Path
import os
CODE_ROOT = Path(__file__).resolve().parent
ROOT = Path(os.environ.get('CRC_HLAII_OUTPUT', CODE_ROOT / 'outputs')).resolve()
