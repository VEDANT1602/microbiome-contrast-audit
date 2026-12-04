"""Regression and independent calculation checks for both diagnostic extensions."""

from fractions import Fraction
from itertools import combinations, product
import unittest

import numpy as np
from scipy.sparse import csr_matrix
from scipy.spatial.distance import pdist, squareform

from discriminator import evaluate, rank_features
from exposure_audit import score_group


class CompleteProfileAudit(unittest.TestCase):
    def test_hellinger_distance_permanova_matches_regression(self):
        counts = np.array([[1,2,1], [2,1,1], [0,3,1], [1,1,2], [3,1,0], [1,3,0],
                           [2,1,1], [0,1,3], [3,0,1], [0,2,2], [2,0,2], [1,0,3]])
        high = np.array([True,True,False,True,False,False,False,False,True,True,False,True])
        site = np.repeat([0,1,2], 4)
        h = np.sqrt(counts / counts.sum(axis=1)[:,None])
        # Construct a centered Gram matrix from pairwise Hellinger distances,
        # then compute multivariate sums of squares using projection matrices.
        n = len(h)
        center = np.eye(n) - np.ones((n,n))/n
        distance_sq = squareform(pdist(h, metric="sqeuclidean"))/2
        gram = -.5 * center @ distance_sq @ center
        nuisance = np.eye(3)[site]
        design = np.column_stack((nuisance, high))
        p0 = nuisance @ np.linalg.pinv(nuisance)
        p1 = design @ np.linalg.pinv(design)
        added = np.trace((p1-p0) @ gram)
        full_residual = np.trace((np.eye(n)-p1) @ gram)
        got = score_group(csr_matrix(h), high, site, np.random.default_rng(4), permutations=127)
        self.assertAlmostEqual(got["partial_r2"], added/(added+full_residual))
        self.assertAlmostEqual(got["pseudo_f"], added / (full_residual/(n-4)))
        self.assertEqual(got["denominator_df"], 8)
        self.assertEqual(got["permutation_p"], (1+got["permutations_at_or_above"])/128)


class TwoSampleClassifier(unittest.TestCase):
    def test_summaries_are_invariant_to_feature_identity(self):
        expected = [np.log1p(2), .8, 1, 1, 1, 1]
        for counts in ([1000,250,0], [0,250,0,1000], [250,1000]):
            np.testing.assert_allclose(rank_features(np.array(counts)), expected)

    def test_exact_stratified_shuffle_and_auc(self):
        diet = np.repeat([0,1], [4,6])
        label = np.array([0,0,1,1,0,0,0,1,1,1])
        scores = np.array([-2., .1, .2, .2, -.5, -.1, .3, -.2, .6, .8])
        got = evaluate(scores, (None, label, diet, 0))
        pred = scores >= 0
        observed = np.count_nonzero(pred == label)
        arrangements = [tuple(combinations(np.flatnonzero(diet==g), n)) for g,n in ((0,2),(1,3))]
        extreme = 0
        for a,b in product(*arrangements):
            permuted = np.zeros_like(label)
            permuted[list(a+b)] = 1
            extreme += np.count_nonzero(pred == permuted) >= observed
        exact = Fraction(int(extreme),len(arrangements[0])*len(arrangements[1]))
        self.assertAlmostEqual(got["label_permutation_p"], float(exact))
        self.assertAlmostEqual(got["balanced_accuracy"], observed/len(label))
        auc = 0.
        for g in (0,1):
            pos = scores[(diet==g) & (label==1)]
            neg = scores[(diet==g) & (label==0)]
            comparisons = [int(p>q)+.5*int(p==q) for p,q in product(pos,neg)]
            auc += len(pos)*2/len(label)*np.mean(comparisons)
        self.assertAlmostEqual(got["within_diet_auc"], auc)
        self.assertLess(got["conservative_lower95"], got["balanced_accuracy"])
        self.assertGreater(got["conservative_upper95"], got["balanced_accuracy"])


if __name__ == "__main__":
    unittest.main()
