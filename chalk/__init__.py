"""Chalk, a forgiving single-line mathematical language."""

from .intent_resolver import chalk
from .parser import parse_chalk

__all__ = ['chalk', 'parse_chalk']
