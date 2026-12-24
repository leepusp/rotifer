"""
Names kept for code that imports ``rotifer.pandas.functions``.

This module re-exports :func:`~rotifer.pandas.text.pad`, :func:`~rotifer.pandas.text.to_color` and ``config`` from
:mod:`rotifer.pandas.text`, and :func:`~rotifer.pandas.display.optimize_memory_usage`,
:func:`~rotifer.pandas.display.print_everything` and :func:`~rotifer.pandas.display.show_display_options` from
:mod:`rotifer.pandas.display`. New code can import them from
:mod:`rotifer.pandas` or from those modules. ``config`` is the configuration
loaded under the key ``rotifer.pandas.functions``.
"""

from .text import pad, to_color, config
from .display import optimize_memory_usage, print_everything, show_display_options
