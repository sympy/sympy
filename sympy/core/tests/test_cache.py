from __future__ import annotations
from contextlib import redirect_stdout
from functools import wraps
import io
import sys
from sympy.core.cache import (
    CACHE, SYMPY_CACHE_SIZE, USE_CACHE, _cache, cacheit, cached_property,
    clear_cache, lazy_function,
)
from sympy.core.coreerrors import LazyExceptionMessage
from sympy.testing.pytest import raises

try:
    import pytest
except ImportError:
    def _thread_unsafe(**kwargs):
        return lambda func: func
    thread_unsafe = _thread_unsafe
else:
    thread_unsafe = pytest.mark.thread_unsafe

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


def test_cache_container():
    class CustomCache:
        def __init__(self):
            self.data = {1: 2}

        def cache_clear(self):
            self.data.clear()

    custom = CustomCache()
    inner = CustomCache()

    @wraps(inner)
    def wrapped():
        pass

    local_cache = _cache([custom, wrapped])
    local_cache.clear_cache()
    assert custom.data == {}
    assert inner.data == {}


@thread_unsafe(reason="redirects sys.stdout and clears process-global CACHE")
def test_clear_cache():
    class CustomCache:
        def __init__(self):
            self.data = {1: 2}

        def cache_clear(self):
            self.data.clear()

    class InfoCache(CustomCache):
        def cache_info(self):
            return "info"

    custom = CustomCache()
    inner = InfoCache()

    @wraps(inner)
    def wrapped():
        pass

    local_cache = _cache([custom, wrapped])
    buf = io.StringIO()
    with redirect_stdout(buf):
        local_cache.print_cache()
    output = buf.getvalue()
    assert "CustomCache None" in output
    assert "wrapped info" in output

    calls = []
    cache_len = len(CACHE)

    @cacheit
    def f(x):
        calls.append(x)
        return x + 1

    try:
        assert f(1) == 2
        assert f(1) == 2
        if USE_CACHE == 'no':
            assert len(calls) == 2
            clear_cache()
            assert f(1) == 2
            assert len(calls) == 3
        elif USE_CACHE == 'yes':
            expected = 2 if SYMPY_CACHE_SIZE == 0 else 1
            assert len(calls) == expected
            clear_cache()
            assert f(1) == 2
            assert len(calls) == expected + 1
        elif USE_CACHE == 'debug':
            expected = 4 if SYMPY_CACHE_SIZE == 0 else 3
            assert len(calls) == expected
            clear_cache()
            assert f(1) == 2
            assert len(calls) == expected + 2
    finally:
        del CACHE[cache_len:]
