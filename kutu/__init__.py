"""Kutu: exact range search over many boxes whose bounds are kept with a few bits, and the bits go where the logged queries cut."""
from .index import METHODS, Answers, Index, compare, gulls

__all__ = ["Index", "Answers", "METHODS", "compare", "gulls"]
__version__ = "0.1.0"
