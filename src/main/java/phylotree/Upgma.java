package phylotree;

import java.util.ArrayList;
import java.util.List;

/**
 * UPGMA (Sokal &amp; Michener, 1958): repeatedly join the two closest clusters;
 * the distance from a merged cluster to another cluster is the
 * cluster-size-weighted arithmetic mean, so every original taxon pair counts
 * equally. The new node sits at height d/2, which assumes a molecular clock
 * and yields a rooted, ultrametric tree.
 */
public final class Upgma {
    private Upgma() {}

    private record Cluster(TreeNode node, int size) {}

    public static TreeNode build(DistanceMatrix dm) {
        int n = dm.size();
        if (n == 0) throw new IllegalArgumentException("empty distance matrix");
        List<Cluster> clusters = new ArrayList<>();
        for (String name : dm.names()) clusters.add(new Cluster(new TreeNode(name), 1));
        // Working matrix aligned with `clusters`.
        List<List<Double>> d = new ArrayList<>();
        for (int i = 0; i < n; i++) {
            List<Double> row = new ArrayList<>();
            for (int j = 0; j < n; j++) row.add(dm.get(i, j));
            d.add(row);
        }
        while (clusters.size() > 1) {
            int bi = -1, bj = -1;
            double best = Double.POSITIVE_INFINITY;
            for (int i = 0; i < clusters.size(); i++)
                for (int j = i + 1; j < clusters.size(); j++)
                    if (d.get(i).get(j) < best) { best = d.get(i).get(j); bi = i; bj = j; }
            Cluster a = clusters.get(bi), b = clusters.get(bj);
            TreeNode parent = new TreeNode("");
            parent.height = best / 2.0;
            a.node().branchLength = parent.height - a.node().height;
            b.node().branchLength = parent.height - b.node().height;
            parent.children.add(a.node());
            parent.children.add(b.node());
            Cluster merged = new Cluster(parent, a.size() + b.size());

            List<Cluster> nextClusters = new ArrayList<>();
            List<Integer> keep = new ArrayList<>();
            for (int k = 0; k < clusters.size(); k++)
                if (k != bi && k != bj) { nextClusters.add(clusters.get(k)); keep.add(k); }
            int m = nextClusters.size() + 1;
            List<List<Double>> nd = new ArrayList<>();
            for (int i = 0; i < m; i++) {
                List<Double> row = new ArrayList<>();
                for (int j = 0; j < m; j++) row.add(0.0);
                nd.add(row);
            }
            for (int x = 0; x < keep.size(); x++) {
                for (int y = 0; y < keep.size(); y++)
                    nd.get(x).set(y, d.get(keep.get(x)).get(keep.get(y)));
                double dist = (a.size() * d.get(bi).get(keep.get(x))
                             + b.size() * d.get(bj).get(keep.get(x))) / (a.size() + b.size());
                nd.get(x).set(m - 1, dist);
                nd.get(m - 1).set(x, dist);
            }
            nextClusters.add(merged);
            clusters = nextClusters;
            d = nd;
        }
        TreeNode root = clusters.get(0).node();
        root.branchLength = 0;
        return root;
    }
}
