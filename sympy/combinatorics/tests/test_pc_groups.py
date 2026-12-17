from __future__ import annotations
from sympy.combinatorics.permutations import Permutation
from sympy.combinatorics.perm_groups import PermutationGroup
from sympy.combinatorics.pc_groups import PolycyclicGroup
from sympy.combinatorics.named_groups import SymmetricGroup, AlternatingGroup, DihedralGroup
from sympy.matrices import Matrix

def _evaluate_word(word, perm, identity):
    result = identity
    for s, e in word:
        result *= perm[s]**e
    return result


def _check_pc_presentation(G, P):
    pcgs, series, orders = P.pcgs, P.pc_series, P.relative_order
    n = len(pcgs)
    assert len(series) == n + 1
    assert len(orders) == n
    assert series[0].equals(G)
    assert series[-1].order() == 1

    for i, (g, r) in enumerate(zip(pcgs, orders)):
        H, K = series[i:i+2]
        assert set(H.generators) == set(pcgs[i:])
        assert K.is_normal(H)
        assert r > 1 and H.order() == r*K.order()
        assert g in H and g not in K
        assert g**r in K

    C = P.collector
    gens = C.free_group.generators
    perm = dict(zip(C.free_group.symbols, pcgs))
    index = dict(zip(C.free_group.symbols, range(n)))
    expected = {x**r: i for i, (x, r) in enumerate(zip(gens, orders))}
    expected.update({gens[j]**-1*gens[i]*gens[j]: j
                     for j in range(n) for i in range(j+1, n)})
    assert C.pc_presentation.keys() == expected.keys()
    for lhs, rhs in C.pc_presentation.items():
        assert (_evaluate_word(lhs, perm, G.identity)
                == _evaluate_word(rhs, perm, G.identity)), (lhs, rhs)
        prev = expected[lhs]
        for s, e in rhs:
            i = index[s]
            assert prev < i and 0 < e < orders[i], (lhs, rhs)
            prev = i


def test_pc_presentation():
    Groups = [SymmetricGroup(3), SymmetricGroup(4), SymmetricGroup(9).sylow_subgroup(3),
         SymmetricGroup(9).sylow_subgroup(2), SymmetricGroup(8).sylow_subgroup(2), DihedralGroup(10)]

    S = SymmetricGroup(125).sylow_subgroup(5)
    G = S.derived_series()[2]
    Groups.append(G)

    G = SymmetricGroup(25).sylow_subgroup(5)
    Groups.append(G)

    S = SymmetricGroup(11**2).sylow_subgroup(11)
    G = S.derived_series()[2]
    Groups.append(G)

    for G in Groups:
        _check_pc_presentation(G, G.polycyclic_group())


def test_collected_word_power_relation():
    pcgs = [Permutation(0, 1, 2, 3), Permutation(0, 2, 1, size=4),
            Permutation(0, 1)(2, 3), Permutation(0, 3)(1, 2)]
    series = [PermutationGroup(pcgs[i:]) for i in range(len(pcgs))]
    series.append(PermutationGroup(Permutation(3)))
    pc_group = PolycyclicGroup(pcgs, series, [2, 3, 2, 2])
    _check_pc_presentation(series[0], pc_group)
    collector = pc_group.collector
    x0, x1, x2, x3 = collector.free_group.generators
    perm = dict(zip(collector.free_group.symbols, pcgs))

    def check(w, expected):
        result = collector.collected_word(w)
        assert result == expected
        assert (_evaluate_word(result, perm, series[0].identity)
                == _evaluate_word(w, perm, series[0].identity))

    assert collector.pc_presentation[x0**2] == x2*x3
    check(x0**2, x2*x3)
    check(x0**3, x0*x2*x3)
    check(x0**-1, x0*x2*x3)
    check(x0**-2, x2*x3)  # issue 28637
    check(x0**4, collector.free_group.identity)
    # Preserve the unconsumed letter of x1**2, and reduce the boundaries.
    assert collector.minimal_uncollected_subword(x2*x1**2) == (x2*x1).array_form
    check(x2*x1**2, x1**2*x3)
    check(x0*x2*x1**2*x3, x0*x1**2)
    for g in series[0].generate_dimino():
        exponents = collector.exponent_vector(g)
        reconstructed = series[0].identity
        for gen, exp in zip(pcgs, exponents):
            reconstructed *= gen**exp
        assert reconstructed == g


def test_polycyclic_group_redundant_generators():
    G = PermutationGroup([Permutation(1, 3), Permutation(0, 2),
                          Permutation(0, 2, 3, 1)])
    pc_group = G.polycyclic_group()
    pcgs = pc_group.pcgs
    _check_pc_presentation(G, pc_group)
    for g in G.generate_dimino():
        exponents = pc_group.collector.exponent_vector(g)
        reconstructed = G.identity
        for gen, exp in zip(pcgs, exponents):
            reconstructed *= gen**exp
        assert reconstructed == g


def test_exponent_vector():

    Groups = [SymmetricGroup(3), SymmetricGroup(4), SymmetricGroup(9).sylow_subgroup(3),
         SymmetricGroup(9).sylow_subgroup(2), SymmetricGroup(8).sylow_subgroup(2)]

    for G in Groups:
        PcGroup = G.polycyclic_group()
        collector = PcGroup.collector

        pcgs = PcGroup.pcgs
        # free_group = collector.free_group

        for gen in G.generators:
            exp = collector.exponent_vector(gen)
            g = Permutation()
            for i in range(len(exp)):
                g = g*pcgs[i]**exp[i] if exp[i] else g
            assert g == gen


def test_induced_pcgs():
    G = [SymmetricGroup(9).sylow_subgroup(3), SymmetricGroup(20).sylow_subgroup(2), AlternatingGroup(4),
    DihedralGroup(4), DihedralGroup(10), DihedralGroup(9), SymmetricGroup(3), SymmetricGroup(4)]

    for g in G:
        PcGroup = g.polycyclic_group()
        collector = PcGroup.collector
        gens = list(g.generators)
        ipcgs = collector.induced_pcgs(gens)
        m = []
        for i in ipcgs:
            m.append(collector.exponent_vector(i))
        assert Matrix(m).is_upper


def test_induced_pcgs_final_depth():
    G = SymmetricGroup(3)
    H = G.sylow_subgroup(2)
    pc_group = H.polycyclic_group()
    collector = pc_group.collector

    ipcgs = collector.induced_pcgs(H.generators[:])
    assert len(ipcgs) > 0

    for gen in H.generators:
        e = collector.constructive_membership_test(ipcgs, gen)
        assert e != False

        reconstructed = H.identity
        for i, exp in enumerate(e):
            reconstructed = reconstructed * ipcgs[i]**exp
        assert reconstructed == gen

    identity = H.identity
    e_identity = collector.constructive_membership_test(ipcgs, identity)
    assert e_identity == [0]
