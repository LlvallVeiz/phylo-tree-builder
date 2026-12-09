package phylotree;

import java.util.ArrayList;
import java.util.List;

/**
 * A node in a phylogenetic tree. Leaves carry a taxon name; internal nodes
 * usually have an empty name. {@code branchLength} is the length of the edge
 * to the parent (0 for the root). {@code height} is used by UPGMA
 * (distance from the node down to its leaves).
 */
public final class TreeNode {
    public String name;
    public double branchLength;
    public double height;
    public final List<TreeNode> children = new ArrayList<>();

    public TreeNode(String name) { this.name = name; }
    public TreeNode(String name, double branchLength) {
        this.name = name;
        this.branchLength = branchLength;
    }
    public boolean isLeaf() { return children.isEmpty(); }

    public List<String> leafNames() {
        List<String> out = new ArrayList<>();
        collectLeaves(out);
        return out;
    }
    private void collectLeaves(List<String> out) {
        if (isLeaf()) out.add(name);
        else for (TreeNode c : children) c.collectLeaves(out);
    }
    public int leafCount() { return leafNames().size(); }

    /** Sum of all branch lengths below (and excluding) this node. */
    public double totalLength() {
        double sum = 0;
        for (TreeNode c : children) sum += c.branchLength + c.totalLength();
        return sum;
    }
}
