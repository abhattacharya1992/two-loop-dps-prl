#!/usr/bin/env python3
"""Temporarily bind one rational kinematic point in the unchanged survey modules."""
from contextlib import contextmanager
from fractions import Fraction as F
import importlib
import inspect
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
SCAN = os.environ.get('PINCH_SCAN_DIR', os.path.normpath(
    os.path.join(HERE, '..', 'pinch_scan')))
if SCAN not in sys.path:
    sys.path.insert(0, SCAN)

import power as P
import power_loops as PL
import power_zz as Z
import labellings as L
import reduced as R


@contextmanager
def point_context(x, y, extra_modules=()):
    """Rebind module constants and inherited x/y defaults, then restore them.

    The function also accepts the item-1 modules as extra_modules. Child workers
    created by fork inherit the selected point. Point-dependent caches are
    cleared on entry and exit; no cache contents are scientific output.
    """
    if isinstance(x, float) or isinstance(y, float):
        raise TypeError('Kinematic fractions must be exact')
    x, y = F(x), F(y)
    if not (0 < x < 1 and 0 < y < 1):
        raise ValueError('The fractions must lie strictly between zero and one')
    modules = [P, PL, Z, L, R]
    try:
        modules.append(importlib.import_module('scalings'))
    except ModuleNotFoundError as error:
        if error.name != 'scalings':
            raise
    modules.extend(extra_modules)
    modules = list({id(module): module for module in modules}.values())
    old_x, old_y = P.X0, P.Y0
    changed, saved_functions, saved_constants = [], [], []

    def clear_caches():
        for module in modules:
            for name, value in vars(module).items():
                if name.endswith('_cache') and isinstance(value, dict):
                    value.clear()

    try:
        for module in modules:
            for name, function in inspect.getmembers(module, inspect.isfunction):
                if function.__module__ != module.__name__:
                    continue
                positional = [parameter for parameter in inspect.signature(function).parameters.values()
                              if parameter.kind in (parameter.POSITIONAL_ONLY,
                                                    parameter.POSITIONAL_OR_KEYWORD)]
                defaults = function.__defaults__
                new_defaults = list(defaults or ())
                touched = False
                for index, parameter in enumerate(positional[-len(new_defaults):] if new_defaults else ()):
                    old = new_defaults[index]
                    if parameter.name == 'x' and old == old_x:
                        new_defaults[index] = x
                        touched = True
                    elif parameter.name == 'y' and old == old_y:
                        new_defaults[index] = y
                        touched = True
                keyword = function.__kwdefaults__
                new_keyword = dict(keyword or {})
                for key, old, new in (('x', old_x, x), ('y', old_y, y)):
                    if key in new_keyword and new_keyword[key] == old:
                        new_keyword[key] = new
                        touched = True
                if touched:
                    saved_functions.append((function, defaults, keyword))
                    function.__defaults__ = tuple(new_defaults) if defaults is not None else None
                    function.__kwdefaults__ = new_keyword if keyword is not None else None
                    changed.append(module.__name__ + '.' + name)
            for name, value in (('X0', x), ('Y0', y)):
                if hasattr(module, name):
                    saved_constants.append((module, name, getattr(module, name)))
                    setattr(module, name, value)
        clear_caches()
        assert P.X0 == x and P.Y0 == y
        yield tuple(sorted(changed))
    finally:
        for function, defaults, keyword in reversed(saved_functions):
            function.__defaults__ = defaults
            function.__kwdefaults__ = keyword
        for module, name, value in reversed(saved_constants):
            setattr(module, name, value)
        clear_caches()
