from __future__ import annotations
import importlib.util
import os
import sys
from sympy.core import cache as sympy_cache
from sympy.core.cache import cacheit, cached_property, lazy_function
from sympy.core.coreerrors import LazyExceptionMessage
from sympy.testing.pytest import raises

def test_cacheit_doc():
    @cacheit
    def testfn():
        "test docstring"
        pass

    assert testfn.__doc__ == "test docstring"
    assert testfn.__name__ == "testfn"

def test_cacheit_unhashable():
    @cacheit
    def testit(x):
        return x

    assert testit(1) == 1
    assert testit(1) == 1
    a = {}
    assert testit(a) == {}
    a[1] = 2
    assert testit(a) == {1: 2}

def test_cachit_exception():
    # Make sure the cache doesn't call functions multiple times when they
    # raise TypeError

    a = []

    @cacheit
    def testf(x):
        a.append(0)
        raise TypeError

    raises(TypeError, lambda: testf(1))
    assert len(a) == 1

    a.clear()
    # Unhashable type
    raises(TypeError, lambda: testf([]))
    assert len(a) == 1

    @cacheit
    def testf2(x):
        a.append(0)
        raise TypeError("Error")

    a.clear()
    raises(TypeError, lambda: testf2(1))
    assert len(a) == 1

    a.clear()
    # Unhashable type
    raises(TypeError, lambda: testf2([]))
    assert len(a) == 1

def test_cacheit_nonstring_exception():
    rendered = []

    def render_message():
        rendered.append(True)
        return "error"

    for message in (None, 1, LazyExceptionMessage(render_message)):
        error = TypeError(message)
        calls = []

        @cacheit
        def testf(x):
            calls.append(x)
            raise error

        for arg in (1, []):
            calls.clear()
            with raises(TypeError) as exc:
                testf(arg)
            assert exc.value is error
            assert calls == [arg]
        assert rendered == []


def test_cached_property():
    class A:
        def __init__(self, value):
            self.value = value
            self.calls = 0

        @cached_property
        def prop(self):
            self.calls = self.calls + 1
            return self.value

    a = A(2)
    assert a.calls == 0
    assert a.prop == 2
    assert a.calls == 1
    assert a.prop == 2
    assert a.calls == 1
    b = A(None)
    assert b.prop is None


def test_lazy_function():
    module_name='xmlrpc.client'
    function_name = 'gzip_decode'
    lazy = lazy_function(module_name, function_name)
    assert lazy(b'') == b''
    assert module_name in sys.modules
    assert function_name in str(lazy)
    repr_lazy = repr(lazy)
    assert 'LazyFunction' in repr_lazy
    assert function_name in repr_lazy

    lazy = lazy_function('sympy.core.cache', 'cheap')


def test_invalid_cache_size():
    spec = importlib.util.spec_from_file_location("_sympy_cache_test", sympy_cache.__file__)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    old = os.environ.get('SYMPY_CACHE_SIZE')
    os.environ['SYMPY_CACHE_SIZE'] = 'abc'
    try:
        with raises(RuntimeError) as exc:
            spec.loader.exec_module(mod)
        assert str(exc.value) == (
            'SYMPY_CACHE_SIZE must be a valid integer or None. Got: abc'
        )
    finally:
        if old is None:
            os.environ.pop('SYMPY_CACHE_SIZE', None)
        else:
            os.environ['SYMPY_CACHE_SIZE'] = old
