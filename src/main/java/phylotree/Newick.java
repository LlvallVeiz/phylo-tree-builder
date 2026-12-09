package phylotree;

import java.util.Locale;

/** Newick serialisation and parsing (round-trip safe for names we emit). */
public final class Newick {
    private Newick() {}

    public static String write(TreeNode root) {
        StringBuilder sb = new StringBuilder();
        write(root, sb, true);
        sb.append(';');
        return sb.toString();
    }

    private static void write(TreeNode node, StringBuilder sb, boolean isRoot) {
        if (!node.isLeaf()) {
            sb.append('(');
            for (int i = 0; i < node.children.size(); i++) {
                if (i > 0) sb.append(',');
                write(node.children.get(i), sb, false);
            }
            sb.append(')');
        }
        if (node.name != null && !node.name.isEmpty()) sb.append(quote(node.name));
        double len = Math.abs(node.branchLength) < 5e-7 ? 0.0 : node.branchLength;
        if (!isRoot) sb.append(':').append(String.format(Locale.ROOT, "%.6f", len));
    }

    private static String quote(String name) {
        if (name.matches("[A-Za-z0-9_.-]+")) return name;
        return "'" + name.replace("'", "''") + "'";
    }

    public static TreeNode parse(String text) {
        Parser p = new Parser(text.trim());
        TreeNode root = p.parseNode();
        p.expect(';');
        p.skipWs();
        if (!p.atEnd()) throw new IllegalArgumentException("trailing characters after ';'");
        return root;
    }

    private static final class Parser {
        private final String s;
        private int pos;
        Parser(String s) { this.s = s; }
        boolean atEnd() { return pos >= s.length(); }
        void skipWs() { while (!atEnd() && Character.isWhitespace(s.charAt(pos))) pos++; }
        void expect(char c) {
            skipWs();
            if (atEnd() || s.charAt(pos) != c)
                throw new IllegalArgumentException("expected '" + c + "' at position " + pos);
            pos++;
        }
        TreeNode parseNode() {
            skipWs();
            TreeNode node;
            if (!atEnd() && s.charAt(pos) == '(') {
                pos++;
                node = new TreeNode("");
                while (true) {
                    node.children.add(parseNode());
                    skipWs();
                    if (!atEnd() && s.charAt(pos) == ',') { pos++; continue; }
                    break;
                }
                expect(')');
            } else {
                node = new TreeNode("");
            }
            node.name = parseName();
            skipWs();
            if (!atEnd() && s.charAt(pos) == ':') {
                pos++;
                node.branchLength = parseNumber();
            }
            return node;
        }
        String parseName() {
            skipWs();
            if (atEnd()) return "";
            if (s.charAt(pos) == '\'') {
                pos++;
                StringBuilder sb = new StringBuilder();
                while (!atEnd()) {
                    char c = s.charAt(pos++);
                    if (c == '\'') {
                        if (!atEnd() && s.charAt(pos) == '\'') { sb.append('\''); pos++; }
                        else break;
                    } else sb.append(c);
                }
                return sb.toString();
            }
            int start = pos;
            while (!atEnd() && ",():;".indexOf(s.charAt(pos)) < 0) pos++;
            return s.substring(start, pos).trim();
        }
        double parseNumber() {
            skipWs();
            int start = pos;
            while (!atEnd() && "+-0123456789.eE".indexOf(s.charAt(pos)) >= 0) pos++;
            if (start == pos) throw new IllegalArgumentException("expected branch length at " + pos);
            return Double.parseDouble(s.substring(start, pos));
        }
    }
}
