from __future__ import annotations
from sympy.combinatorics.permutations import Permutation
from sympy.combinatorics.perm_groups import PermutationGroup
from sympy.combinatorics.pc_groups import PolycyclicGroup
from sympy.combinatorics.named_groups import SymmetricGroup, AlternatingGroup, DihedralGroup
from sympy.matrices import Matrix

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
        PcGroup = G.polycyclic_group()
        collector = PcGroup.collector
        pc_presentation = collector.pc_presentation

        pcgs = PcGroup.pcgs
        free_group = collector.free_group
        free_to_perm = {}
        for s, g in zip(free_group.symbols, pcgs):
            free_to_perm[s] = g

        for k, v in pc_presentation.items():
            k_array = k.array_form
            if v != ():
                v_array = v.array_form

            lhs = Permutation()
            for gen in k_array:
                s = gen[0]
                e = gen[1]
                lhs = lhs*free_to_perm[s]**e

            if v == ():
                assert lhs.is_identity
                continue

            rhs = Permutation()
            for gen in v_array:
                s = gen[0]
                e = gen[1]
                rhs = rhs*free_to_perm[s]**e

            assert lhs == rhs


def test_collected_word_power_relation():
    pcgs = [Permutation(0, 1, 2, 3), Permutation(0, 2, 1, size=4),
            Permutation(0, 1)(2, 3), Permutation(0, 3)(1, 2)]
    series = [PermutationGroup(pcgs[i:]) for i in range(len(pcgs))]
    series.append(PermutationGroup(Permutation(3)))
    pc_group = PolycyclicGroup(pcgs, series, [2, 3, 2, 2])
    collector = pc_group.collector
    x0, _, x2, x3 = collector.free_group.generators
    assert collector.pc_presentation[x0**2] == x2*x3
    assert collector.collected_word(x0**2) == x2*x3
    assert collector.collected_word(x0**3) == x0*x2*x3
    assert collector.collected_word(x0**-1) == x0*x2*x3
    assert collector.collected_word(x0**4) == collector.free_group.identity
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
    for i, H in enumerate(pc_group.pc_series[:-1]):
        assert set(H.generators) == set(pcgs[i:])
    assert pc_group.pc_series[0].equals(G)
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
