from pathlib import Path

import dendropy
from dendropy.calculate import treecompare

from Espalier import MAF


EXAMPLES_DIR = Path(__file__).parent.parent.parent / 'examples'


def _load_tree_pair(ref_name, alt_name):
    taxa = dendropy.TaxonNamespace()
    ref = dendropy.Tree.get(
        path=str(EXAMPLES_DIR / ref_name),
        schema='newick',
        rooting='default-rooted',
        taxon_namespace=taxa,
    )
    alt = dendropy.Tree.get(
        path=str(EXAMPLES_DIR / alt_name),
        schema='newick',
        rooting='default-rooted',
        taxon_namespace=taxa,
    )
    return ref, alt


def _same_topology(tree1, tree2):
    tree1 = tree1.clone(depth=2)
    tree2 = tree2.clone(depth=2)
    if tree1.taxon_namespace is not tree2.taxon_namespace:
        tree2.taxon_namespace = tree1.taxon_namespace
        if hasattr(tree2, 'reconstruct_taxon_namespace'):
            tree2.reconstruct_taxon_namespace()
        else:
            tree2.reindex_subcomponent_taxa()
    tree1.encode_bipartitions()
    tree2.encode_bipartitions()
    return treecompare.symmetric_difference(tree1, tree2) == 0


def test_get_spr_path_reaches_target_tree():
    pairs = [
        ('maf_example_tree1.tre', 'maf_example_tree2.tre'),
        ('reconciler_MLTree_r1.tre', 'reconciler_MLTree_r2.tre'),
    ]

    for ref_name, alt_name in pairs:
        ref, alt = _load_tree_pair(ref_name, alt_name)
        moves, trees = MAF.get_spr_path(ref, alt, return_trees=True)

        assert len(moves) == MAF.get_spr_dist(ref, alt)
        assert len(trees) == len(moves) + 1
        assert _same_topology(trees[0], ref)
        assert _same_topology(trees[-1], alt)

        remaining = [MAF.get_spr_dist(tree, alt) for tree in trees]
        expected = list(range(len(moves), -1, -1))
        assert remaining == expected


def test_get_first_spr_move_matches_examples():
    ref, alt = _load_tree_pair('maf_example_tree1.tre', 'maf_example_tree2.tre')
    move = MAF.get_first_spr_move(ref, alt)
    assert move.subtree_taxa == frozenset(['1', '2'])

    ref, alt = _load_tree_pair('reconciler_MLTree_r1.tre', 'reconciler_MLTree_r2.tre')
    move = MAF.get_first_spr_move(ref, alt)
    assert move.subtree_taxa == frozenset(['9'])


def test_get_first_spr_move_returns_none_for_identical_trees():
    ref, alt = _load_tree_pair('maf_example_tree1.tre', 'maf_example_tree1.tre')
    assert MAF.get_first_spr_move(ref, alt) is None
