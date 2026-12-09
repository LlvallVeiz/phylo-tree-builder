package phylotree;

import java.util.ArrayList;
import java.util.List;

/**
 * Neighbor-joining (Saitou &amp; Nei, 1987). At each step the pair minimising
 * Q(i,j) = (n-2)d(i,j) - r(i) - r(j) is joined, where r(i) is the row sum.
 * No molecular clock is assumed, so the result is an unrooted tree (written
 * here with a trifurcating root). Negative limb lengths, which can occur with
 * non-additive data, are kept as computed rather than silently clamped.
 */
public final class NeighborJoining {
    private NeighborJoining() {}

    public static TreeNode build(DistanceMatrix dm) {
        int n = dm.size();
        if (n == 0) throw new IllegalArgumentException("empty distance matrix");
        List<TreeNode> nodes = new ArrayList<>();
        for (String name : dm.names()) nodes.add(new TreeNode(name));
        if (n == 1) return nodes.get(0);
        List<List<Double>> d = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            List<Double> row = new ArrayList<>();
            for (int j = 0; j < n; j++) row.add(dm.get(i, j));
            d.add(row);
        }
        while (nodes.size() > 3) {
            int m = nodes.size();
            double[] r = new double[m];
            for (int i = 0; i < m; i++)
                for (int j = 0; j < m; j++) r[i] += d.get(i).get(j);
            int bi = -1, bj = -1;
            double best = Double.POSITIVE_INFINITY;
            for (int i = 0; i < m; i++)
                for (int j = i + 1; j < m; j++) {
                    double q = (m - 2) * d.get(i).get(j) - r[i] - r[j];
                    if (q < best) { best = q; bi = i; bj = j; }
                }
            double dij = d.get(bi).get(bj);
            double limbI = dij / 2.0 + (r[bi] - r[bj]) / (2.0 * (m - 2));
            double limbJ = dij - limbI;
            TreeNode parent = new TreeNode("");
            nodes.get(bi).branchLength = limbI;
            nodes.get(bj).branchLength = limbJ;
            parent.children.add(nodes.get(bi));
            parent.children.add(nodes.get(bj));

            List<TreeNode> nextNodes = new ArrayList<>();
            List<Integer> keep = new ArrayList<>();
            for (int k = 0; k < m; k++)
                if (k != bi && k != bj) { nextNodes.add(nodes.get(k)); keep.add(k); }
            int nm = nextNodes.size() + 1;
            List<List<Double>> nd = new ArrayList<>();
            for (int i = 0; i < nm; i++) {
                List<Double> row = new ArrayList<>();
                for (int j = 0; j < nm; j++) row.add(0.0);
                nd.add(row);
            }
            for (int x = 0; x < keep.size(); x++) {
                for (int y = 0; y < keep.size(); y++)
                    nd.get(x).set(y, d.get(keep.get(x)).get(keep.get(y)));
                double dist = (d.get(bi).get(keep.get(x)) + d.get(bj).get(keep.get(x)) - dij) / 2.0;
                nd.get(x).set(nm - 1, dist);
                nd.get(nm - 1).set(x, dist);
            }
            nextNodes.add(parent);
            nodes = nextNodes;
            d = nd;
        }
        TreeNode root = new TreeNode("");
        if (nodes.size() == 2) {
            double half = d.get(0).get(1) / 2.0;
            nodes.get(0).branchLength = half;
            nodes.get(1).branchLength = half;
            root.children.addAll(nodes);
        } else { // exactly 3: exact three-taxon limb lengths
            double dab = d.get(0).get(1), dac = d.get(0).get(2), dbc = d.get(1).get(2);
            nodes.get(0).branchLength = (dab + dac - dbc) / 2.0;
            nodes.get(1).branchLength = (dab + dbc - dac) / 2.0;
            nodes.get(2).branchLength = (dac + dbc - dab) / 2.0;
            root.children.addAll(nodes);
        }
        return root;
    }
}
