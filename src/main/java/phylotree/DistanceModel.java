package phylotree;

/**
 * Pairwise evolutionary distance models for aligned nucleotide sequences.
 *
 * <p>Sites where either sequence has a gap, N or an IUPAC ambiguity code are
 * excluded for that pair (pairwise deletion). Distances are in expected
 * substitutions per site.
 */
public enum DistanceModel {
    P_DISTANCE("p-distance") {
        @Override public double distance(Counts c) { return (double) c.differences() / c.compared(); }
    },
    JUKES_CANTOR("jukes-cantor") {
        @Override public double distance(Counts c) {
            double p = (double) c.differences() / c.compared();
            if (p >= 0.75)
                throw new IllegalArgumentException("Jukes-Cantor undefined: p=" + p
                    + " >= 0.75 (sequences saturated)");
            return -0.75 * Math.log(1.0 - 4.0 * p / 3.0);
        }
    },
    KIMURA_2P("kimura-2p") {
        @Override public double distance(Counts c) {
            double p = (double) c.transitions() / c.compared();   // P in Kimura (1980)
            double q = (double) c.transversions() / c.compared(); // Q in Kimura (1980)
            double a = 1.0 - 2.0 * p - q;
            double b = 1.0 - 2.0 * q;
            if (a <= 0 || b <= 0)
                throw new IllegalArgumentException("Kimura 2-parameter undefined: P=" + p
                    + ", Q=" + q + " (sequences saturated)");
            return -0.5 * Math.log(a * Math.sqrt(b));
        }
    };

    private final String label;
    DistanceModel(String label) { this.label = label; }
    public String label() { return label; }
    public abstract double distance(Counts c);

    /** Site counts for one pair of sequences. */
    public record Counts(int compared, int differences, int transitions, int transversions) {}

    public static Counts count(String a, String b) {
        if (a.length() != b.length())
            throw new IllegalArgumentException("sequences must have equal length");
        int compared = 0, diff = 0, ti = 0, tv = 0;
        for (int i = 0; i < a.length(); i++) {
            char x = a.charAt(i), y = b.charAt(i);
            if (!isBase(x) || !isBase(y)) continue; // pairwise deletion
            compared++;
            if (x != y) {
                diff++;
                if (isTransition(x, y)) ti++; else tv++;
            }
        }
        if (compared == 0)
            throw new IllegalArgumentException("no comparable sites (all gaps/ambiguous)");
        return new Counts(compared, diff, ti, tv);
    }

    public double distance(String a, String b) { return distance(count(a, b)); }

    static boolean isBase(char c) { return c == 'A' || c == 'C' || c == 'G' || c == 'T'; }

    /** Transition: purine&lt;-&gt;purine (A,G) or pyrimidine&lt;-&gt;pyrimidine (C,T). */
    static boolean isTransition(char x, char y) {
        return (x == 'A' && y == 'G') || (x == 'G' && y == 'A')
            || (x == 'C' && y == 'T') || (x == 'T' && y == 'C');
    }

    public static DistanceModel fromName(String name) {
        return switch (name.toLowerCase()) {
            case "p", "p-distance", "pdistance" -> P_DISTANCE;
            case "jc", "jc69", "jukes-cantor", "jukescantor" -> JUKES_CANTOR;
            case "k2p", "k80", "kimura", "kimura-2p" -> KIMURA_2P;
            default -> throw new IllegalArgumentException("unknown model '" + name
                + "' (use p, jc or k2p)");
        };
    }
}
