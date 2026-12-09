package phylotree;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/**
 * CLI entry point.
 *
 * <pre>
 *   distance [--model p|jc|k2p] &lt;file.fasta&gt;
 *   tree     [--model p|jc|k2p] [--method nj|upgma] &lt;file.fasta&gt;
 *   batch    [--model p|jc|k2p|all] [--method nj|upgma|both] &lt;file1&gt; [file2 ...]
 * </pre>
 */
public final class Main {
    public static void main(String[] args) {
        try {
            run(args);
        } catch (IllegalArgumentException | IOException e) {
            System.err.println("error: " + e.getMessage());
            System.exit(1);
        }
    }

    static void run(String[] args) throws IOException {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) {
            System.out.print(USAGE);
            return;
        }
        String command = args[0];
        String modelName = "jc";
        String method = "nj";
        List<Path> files = new ArrayList<>();
        for (int i = 1; i < args.length; i++) {
            switch (args[i]) {
                case "--model" -> modelName = requireValue(args, ++i, "--model");
                case "--method" -> method = requireValue(args, ++i, "--method");
                default -> {
                    if (args[i].startsWith("--"))
                        throw new IllegalArgumentException("unknown option " + args[i]);
                    files.add(Path.of(args[i]));
                }
            }
        }
        if (files.isEmpty()) throw new IllegalArgumentException("no input FASTA file given");
        switch (command) {
            case "distance" -> {
                requireSingle(files, command);
                Alignment aln = FastaParser.parse(files.get(0));
                DistanceModel model = DistanceModel.fromName(modelName);
                System.out.printf(Locale.ROOT, "# %s  taxa=%d sites=%d model=%s%n",
                    files.get(0), aln.taxa(), aln.sites(), model.label());
                System.out.print(DistanceMatrix.fromAlignment(aln, model).format());
            }
            case "tree" -> {
                requireSingle(files, command);
                printTree(files.get(0), DistanceModel.fromName(modelName), method);
            }
            case "batch" -> {
                List<DistanceModel> models = modelName.equals("all")
                    ? List.of(DistanceModel.values())
                    : List.of(DistanceModel.fromName(modelName));
                List<String> methods = method.equals("both") ? List.of("nj", "upgma") : List.of(method);
                for (Path file : files)
                    for (DistanceModel model : models)
                        for (String m : methods) printTree(file, model, m);
            }
            default -> throw new IllegalArgumentException("unknown command '" + command + "'\n" + USAGE);
        }
    }

    private static void printTree(Path file, DistanceModel model, String method) throws IOException {
        Alignment aln = FastaParser.parse(file);
        DistanceMatrix dm = DistanceMatrix.fromAlignment(aln, model);
        TreeNode tree = switch (method.toLowerCase()) {
            case "nj", "neighbor-joining" -> NeighborJoining.build(dm);
            case "upgma" -> Upgma.build(dm);
            default -> throw new IllegalArgumentException("unknown method '" + method + "' (use nj or upgma)");
        };
        System.out.printf(Locale.ROOT, "# %s  taxa=%d sites=%d model=%s method=%s%n",
            file, aln.taxa(), aln.sites(), model.label(), method.toLowerCase());
        System.out.println("Newick: " + Newick.write(tree));
        System.out.print(AsciiTree.render(tree));
        System.out.printf(Locale.ROOT,
            "total branch length: %.6f%n"
            + "cophenetic correlation: %.6f%n"
            + "max |input - patristic|: %.6f%n"
            + "ultrametric (tol 1e-9): %s%n%n",
            tree.totalLength(),
            TreeStats.copheneticCorrelation(tree, dm),
            TreeStats.maxAbsError(tree, dm),
            TreeStats.isUltrametric(tree, 1e-9));
    }

    private static String requireValue(String[] args, int i, String opt) {
        if (i >= args.length) throw new IllegalArgumentException(opt + " needs a value");
        return args[i];
    }
    private static void requireSingle(List<Path> files, String command) {
        if (files.size() != 1)
            throw new IllegalArgumentException(command + " takes exactly one file (use batch for many)");
    }

    private static final String USAGE = """
        phylo-tree-builder - distance-based phylogenetic trees from aligned FASTA

        Usage:
          distance [--model p|jc|k2p] <file.fasta>
          tree     [--model p|jc|k2p] [--method nj|upgma] <file.fasta>
          batch    [--model p|jc|k2p|all] [--method nj|upgma|both] <file1> [file2 ...]

        Models: p = p-distance, jc = Jukes-Cantor (1969), k2p = Kimura 2-parameter (1980).
        Input must already be aligned (all sequences the same length).
        """;
}
