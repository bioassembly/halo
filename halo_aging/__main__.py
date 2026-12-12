"""Allow invoking HALO CLI via `python -m halo_aging`."""
from .cli import main

if __name__ == "__main__":
    raise SystemExit(main())
