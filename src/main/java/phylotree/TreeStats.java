package phylotree;

import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Diagnostics comparing a built tree against its input distance matrix. */
public final class TreeStats {
    private TreeStats() {}

    /** Patristic (tree path) distance between every pair of leaves, in `names` order. */
    public static double[][] patristic(TreeNode root, List<String> names) {
        Map<String, List<TreeNode>> paths = new HashMap<>();
        Map<String, List<Double>> depths = new HashMap<>();
        collect(root, new ArrayList<>(), new ArrayList<>(), 0.0, paths, depths);
        int n = names.size();
        double[][] out = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                List<TreeNode> pa = paths.get(names.get(i));
                List<TreeNode> pb = paths.get(names.get(j));
                if (pa == null || pb == null)
                    throw new IllegalArgumentException("taxon missing from tree");
                int k = 0;
                while (k < pa.size() && k < pb.size() && pa.get(k) == pb.get(k)) k++;
                double lcaDepth = depths.get(names.get(i)).get(k - 1);
                double dist = depths.get(names.get(i)).get(pa.size() - 1)
                            + depths.get(names.get(j)).get(pb.size() - 1) - 2 * lcaDepth;
                out[i][j] = dist;
                out[j][i] = dist;
            }
        return out;
    }

    private static void collect(TreeNode node, List<TreeNode> path, List<Double> depthPath,
                                double depth, Map<String, List<TreeNode>> paths,
                                Map<String, List<Double>> depths) {
        path.add(node);
        depthPath.add(depth);
        if (node.isLeaf()) {
            paths.put(node.name, List.copyOf(path));
            depths.put(node.name, List.copyOf(depthPath));
        } else {
            for (TreeNode c : node.children)
                collect(c, path, depthPath, depth + c.branchLength, paths, depths);
        }
        path.remove(path.size() - 1);
        depthPath.remove(depthPath.size() - 1);
    }

    /** Pearson correlation between input distances and patristic distances. */
    public static double copheneticCorrelation(TreeNode root, DistanceMatrix dm) {
        double[][] pat = patristic(root, dm.names());
        List<Double> x = new ArrayList<>(), y = new ArrayList<>();
        for (int i = 0; i < dm.size(); i++)
            for (int j = i + 1; j < dm.size(); j++) { x.add(dm.get(i, j)); y.add(pat[i][j]); }
        double mx = x.stream().mapToDouble(Double::doubleValue).average().orElse(0);
        double my = y.stream().mapToDouble(Double::doubleValue).average().orElse(0);
        double sxy = 0, sxx = 0, syy = 0;
        for (int i = 0; i < x.size(); i++) {
            sxy += (x.get(i) - mx) * (y.get(i) - my);
            sxx += (x.get(i) - mx) * (x.get(i) - mx);
            syy += (y.get(i) - my) * (y.get(i) - my);
        }
        if (sxx == 0 || syy == 0) return Double.NaN;
        return sxy / Math.sqrt(sxx * syy);
    }

    /** Largest |input - patristic| distance over all pairs. */
    public static double maxAbsError(TreeNode root, DistanceMatrix dm) {
        double[][] pat = patristic(root, dm.names());
        double max = 0;
        for (int i = 0; i < dm.size(); i++)
            for (int j = i + 1; j < dm.size(); j++)
                max = Math.max(max, Math.abs(dm.get(i, j) - pat[i][j]));
        return max;
    }

    /** Root-to-tip distances for every leaf. */
    public static List<Double> rootToTip(TreeNode root) {
        List<Double> out = new ArrayList<>();
        rootToTip(root, 0.0, out);
        return out;
    }
    private static void rootToTip(TreeNode node, double depth, List<Double> out) {
        if (node.isLeaf()) { out.add(depth); return; }
        for (TreeNode c : node.children) rootToTip(c, depth + c.branchLength, out);
    }

    /** True when every root-to-tip distance agrees within `tolerance`. */
    public static boolean isUltrametric(TreeNode root, double tolerance) {
        List<Double> tips = rootToTip(root);
        double min = tips.stream().mapToDouble(Double::doubleValue).min().orElse(0);
        double max = tips.stream().mapToDouble(Double::doubleValue).max().orElse(0);
        return max - min <= tolerance;
    }
}
