import sys

if len(sys.argv) > 1 and sys.argv[1] in ("list", "info", "build", "--version", "-h", "--help"):
    from .cli import main                       # command line: no window, no Tk needed
    sys.exit(main() or 0)

from . import bootstrap

sys.exit(bootstrap.main() or 0)
