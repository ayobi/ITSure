"""ITSure: identify fungal ITS2 sequences at an error rate you choose."""

__version__ = "0.3.0"


class Problem(Exception):
    """Something the user can fix. The command line prints the message, without a traceback."""
