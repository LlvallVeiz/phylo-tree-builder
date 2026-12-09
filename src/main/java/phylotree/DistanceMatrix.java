package phylotree;

import java.util.List;
import java.util.Locale;

/** Symmetric pairwise distance matrix with taxon labels. */
public record DistanceMatrix(List<String> names, double[][] values) {
    public DistanceMatrix {
        names = List.copyOf(names);
        int n = names.size();
        if (values.length != n) throw new IllegalArgumentException("matrix size mismatch");
        for (double[] row : values)
            if (row.length != n) throw new IllegalArgumentException("matrix is not square");
    }

    public int size() { return names.size(); }
    public double get(int i, int j) { return values[i][j]; }

    public static DistanceMatrix fromAlignment(Alignment aln, DistanceModel model) {
        int n = aln.taxa();
        double[][] d = new double[n][n];
        for (int i = 0; i < n; i++)
            for (int j = i + 1; j < n; j++) {
                double v = model.distance(aln.sequences().get(i), aln.sequences().get(j));
                d[i][j] = v;
                d[j][i] = v;
            }
        return new DistanceMatrix(aln.names(), d);
    }

    /** Fixed-width text table (labels truncated/padded to the longest name). */
    public String format() {
        int w = names.stream().mapToInt(String::length).max().orElse(0);
        StringBuilder sb = new StringBuilder();
        sb.append(" ".repeat(w));
        for (String name : names) sb.append(String.format(Locale.ROOT, " %10s", name));
        sb.append('\n');
        for (int i = 0; i < size(); i++) {
            sb.append(String.format(Locale.ROOT, "%-" + w + "s", names.get(i)));
            for (int j = 0; j < size(); j++)
                sb.append(String.format(Locale.ROOT, " %10.6f", values[i][j]));
            sb.append('\n');
        }
        return sb.toString();
    }
}
