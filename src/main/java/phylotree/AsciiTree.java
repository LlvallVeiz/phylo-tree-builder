package phylotree;

/** Plain-text cladogram rendering (branch lengths shown, not to scale). */
public final class AsciiTree {
    private AsciiTree() {}

    public static String render(TreeNode root) {
        StringBuilder sb = new StringBuilder();
        sb.append(root.name == null || root.name.isEmpty() ? "(root)" : root.name).append('\n');
        renderChildren(root, "", sb);
        return sb.toString();
    }

    private static void renderChildren(TreeNode node, String prefix, StringBuilder sb) {
        for (int i = 0; i < node.children.size(); i++) {
            TreeNode child = node.children.get(i);
            boolean last = i == node.children.size() - 1;
            sb.append(prefix).append(last ? "`-- " : "|-- ");
            sb.append(child.isLeaf() ? child.name
                    : (child.name == null || child.name.isEmpty() ? "*" : child.name));
            sb.append(String.format(java.util.Locale.ROOT, " [%.6f]", Math.abs(child.branchLength) < 5e-7 ? 0.0 : child.branchLength)).append('\n');
            renderChildren(child, prefix + (last ? "    " : "|   "), sb);
        }
    }
}
