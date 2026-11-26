# -*- coding: utf-8 -*-
#!/usr/bin/env python3
"""
libinclude.py

Helper for keeping each class definition of a branch module in its own file.

The physics modules (quantum_mechanics, optics, mechanics, ...) define their
sub classes (subformulary, qho, qdefho, ABCD, ...) inside the __init__ method
of the main class. These sub classes rely on the global symbols of the module
(created with `global` in define_symbols etc.), and they must be (re)defined
at the moment __init__ runs. To keep exactly this behaviour while storing each
class in a separate file, a sub class file is executed in the global namespace
of the module that uses it:

    # inside quantum_mechanics/quantum_mechanics.py
    qdefho = include_class("qdefho.py", globals())
    self.qdefho = qdefho(self)

Paths are relative to the directory of the main module file
(e.g. "qdefho.py" or "ABCD/thick_lens.py" inside the optics directory).
"""
import os
import re as _re

# Compiled code cache: path -> (modification time, code object).
_code_cache = {}


def _base_dir(namespace):
    """Directory of the module whose global namespace is `namespace`."""
    module_file = namespace.get("__file__")
    if module_file:
        return os.path.dirname(os.path.abspath(module_file))
    return os.getcwd()


def include_class(relpath, namespace):
    """
    Execute the class file `relpath` in the global namespace `namespace`
    and return the class defined in it. The class name must equal the file
    name without the extension, e.g. "qdefho.py" defines class qdefho.

    The class statement is executed with `namespace` as globals, therefore
    its methods see the module symbols exactly as if the class were written
    in the module itself. The class name is not added to `namespace`.
    """
    path = os.path.join(_base_dir(namespace), relpath)
    if not os.path.isfile(path):
        path = os.path.join(os.getcwd(), relpath)
    mtime = os.path.getmtime(path)
    cached = _code_cache.get(path)
    if cached is None or cached[0] != mtime:
        with open(path, encoding="utf-8") as f:
            code = compile(f.read(), path, "exec")
        _code_cache[path] = (mtime, code)
    else:
        code = cached[1]
    local_ns = {}
    exec(code, namespace, local_ns)
    class_name = os.path.splitext(os.path.basename(relpath))[0]
    return local_ns[class_name]


def class_file(obj):
    """
    File in which the class of `obj` is defined, if the class was loaded with
    include_class from its own class file (e.g. ".../quantum_mechanics/qdefho.py"
    for oqmec.qdefho), otherwise None.
    """
    cls = type(obj)
    for member in vars(cls).values():
        func = getattr(member, "__func__", member) # staticmethod/classmethod
        code = getattr(func, "__code__", None)
        if code is None:
            continue
        path = code.co_filename
        if os.path.splitext(os.path.basename(path))[0] == cls.__name__ \
                and os.path.isfile(path):
            return os.path.abspath(path)
    return None


def class_files(obj, name="obj"):
    """
    Collect the sub objects of `obj` (recursively, e.g. oopti.ABCD.thick_lens)
    whose classes come from separate class files.

    Returns a dict {attribute path: class file}, e.g.
        class_files(oqmec, "oqmec") ->
        {"oqmec.subformulary": ".../quantum_mechanics/subformulary.py",
         "oqmec.qdefho":       ".../quantum_mechanics/qdefho.py", ...}
    Aliases of the same object (e.g. oopti.FBG) are listed only once.
    """
    result = {}
    seen = {id(obj)}

    def visit(o, prefix):
        try:
            attributes = list(vars(o).items())
        except TypeError:
            return
        for attr, value in attributes:
            if id(value) in seen:
                continue
            path = class_file(value)
            if path is None:
                continue
            seen.add(id(value))
            result[prefix + "." + attr] = path
            visit(value, prefix + "." + attr)

    visit(obj, name)
    return result


def module_class_files(module_dir):
    """
    All class files of a branch module directory (recursively), i.e. every
    *.py file that defines the class named like the file, except __init__.py
    and the main module file
    (e.g. quantum_mechanics/quantum_mechanics.py, optics/ABCD/ABCD.py are main
    files of their directories but ABCD.py is itself a class file of optics).
    """
    module_dir = os.path.abspath(module_dir)
    main_file = os.path.join(module_dir, os.path.basename(module_dir) + ".py")
    files = []
    for root, dirs, names in os.walk(module_dir):
        dirs[:] = sorted(d for d in dirs if not d.startswith((".", "__")))
        for fname in sorted(names):
            path = os.path.join(root, fname)
            if fname.endswith(".py") and fname != "__init__.py" \
                    and path != main_file and _defines_own_class(path):
                files.append(path)
    return files


def _defines_own_class(path):
    """True if the file defines the class named like the file (class file)."""
    class_name = os.path.splitext(os.path.basename(path))[0]
    pattern = _re.compile(r"^class\s+" + _re.escape(class_name) + r"\s*[(:]", _re.M)
    with open(path, encoding="utf-8") as f:
        return pattern.search(f.read()) is not None
