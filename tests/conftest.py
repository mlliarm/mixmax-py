# Make the packages in src/ importable as in the scripts, which are run from src/.
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "src"))
