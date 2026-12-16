#!/usr/bin/env python3
"""Starts Nanocrystal Builder. Double-click this file, or use the launcher for your system."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from ncbuilder import bootstrap

if __name__ == "__main__":
    sys.exit(bootstrap.main() or 0)
