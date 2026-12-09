import phylotree.*;

import java.util.List;

/**
 * Hand-rolled test harness (no external dependencies).
 * Expected distance values were computed independently of this code
 * (closed-form arithmetic) before being asserted here.
 */
public class TestMain {
    static int passed = 0, failed = 0;

    static void check(String name, boolean ok) {
        if (ok) { passed++; }
        else { failed++; System.out.println("FAIL: " + name); }
    }
    static void close(String name, double actual, double expected) {
        check(name + " (got " + actual + ", want " + expected + ")",
              Math.abs(actual - expected) < 1e-9);
    }
    static void throws_(String name, Runnable r) {
        try { r.run(); check(name + " (no exception)", false); }
        catch (IllegalArgumentException e) { passed++; }
    }

    public static void main(String[] args) {
        // ---------- FASTA parsing ----------
        Alignment aln = FastaParser.parse(">Human some description\nACGT\nACGT\n>Chimp\nacgtacgt\n");
        check("fasta taxa", aln.taxa() == 2);
        check("fasta sites", aln.sites() == 8);
        check("fasta name is first token", aln.names().get(0).equals("Human"));
        check("fasta lower-case normalised", aln.sequences().get(1).equals("ACGTACGT"));
        Alignment rna = FastaParser.parse(">A\nACGU\n>B\nACGT\n");
        check("U normalised to T", rna.sequences().get(0).equals("ACGT"));
        throws_("unequal lengths rejected", () -> FastaParser.parse(">A\nACG\n>B\nACGT\n"));
        throws_("invalid character rejected", () -> FastaParser.parse(">A\nACGX\n>B\nACGT\n"));
        throws_("duplicate names rejected", () -> FastaParser.parse(">A\nACG\n>A\nACG\n"));
        throws_("empty input rejected", () -> FastaParser.parse(""));
        throws_("sequence before header rejected", () -> FastaParser.parse("ACGT\n>A\nACGT\n"));
        throws_("empty record rejected", () -> FastaParser.parse(">A\n>B\nACGT\n"));

        // ---------- distance models (hand-computed) ----------
        String a10 = "AAAAAAAAAA";
        close("p identical", DistanceModel.P_DISTANCE.distance(a10, a10), 0.0);
        close("jc identical", DistanceModel.JUKES_CANTOR.distance(a10, a10), 0.0);
        close("k2p identical", DistanceModel.KIMURA_2P.distance(a10, a10), 0.0);
        // 1 difference in 10 sites -> p = 0.1; JC = -3/4 ln(1 - 4*0.1/3)
        close("p 1/10", DistanceModel.P_DISTANCE.distance(a10, "AAAAAAAAAT"), 0.1);
        close("jc p=0.1", DistanceModel.JUKES_CANTOR.distance(a10, "AAAAAAAAAT"), 0.10732563273050497);
        // that difference is a transversion: P=0, Q=0.1 -> K = -1/2 ln(0.9*sqrt(0.8))
        close("k2p Q=0.1", DistanceModel.KIMURA_2P.distance(a10, "AAAAAAAAAT"), 0.1084661456574656);
        // 20 sites, 2 transitions (A->G) + 1 transversion (A->C): P=0.1, Q=0.05
        String b20 = "GGC" + "A".repeat(17);
        close("k2p P=0.1 Q=0.05", DistanceModel.KIMURA_2P.distance("A".repeat(20), b20), 0.1701811651403471);
        close("p 3/20", DistanceModel.P_DISTANCE.distance("A".repeat(20), b20), 0.15);
        close("jc p=0.15", DistanceModel.JUKES_CANTOR.distance("A".repeat(20), b20), 0.16735766348565728);
        // p = 0.25 -> JC = -3/4 ln(2/3)
        close("jc p=0.25", DistanceModel.JUKES_CANTOR.distance("AAAA", "AAAT"), 0.30409883108112323);
        // counts: transition vs transversion classification
        DistanceModel.Counts c = DistanceModel.count("ACGT", "GCGA");
        check("counts compared", c.compared() == 4);
        check("counts transitions", c.transitions() == 1);   // A->G only
        check("counts transversions", c.transversions() == 1); // T->A
        check("counts differences", c.differences() == 2);
        // pairwise deletion of gaps and ambiguous sites
        close("gap site skipped", DistanceModel.P_DISTANCE.distance("A-GT", "ACGT"), 0.0);
        close("N site skipped", DistanceModel.P_DISTANCE.distance("ANGT", "ACGT"), 0.0);
        close("gap reduces denominator", DistanceModel.P_DISTANCE.distance("A-GA", "ACGT"), 1.0 / 3.0);
        throws_("all-gap pair rejected", () -> DistanceModel.P_DISTANCE.distance("----", "ACGT"));
        throws_("jc saturation rejected", () -> DistanceModel.JUKES_CANTOR.distance("AAAA", "TTTT"));
        throws_("k2p saturation rejected", () -> DistanceModel.KIMURA_2P.distance("AAAA", "CCCC"));
        check("model fromName jc", DistanceModel.fromName("jc") == DistanceModel.JUKES_CANTOR);
        check("model fromName k2p", DistanceModel.fromName("K2P") == DistanceModel.KIMURA_2P);
        throws_("unknown model rejected", () -> DistanceModel.fromName("gtr"));

        // ---------- distance matrix ----------
        Alignment four = FastaParser.parse(">A\nAAAA\n>B\nAAAT\n>C\nTTTT\n>D\nTTTA\n");
        DistanceMatrix dm = DistanceMatrix.fromAlignment(four, DistanceModel.P_DISTANCE);
        close("matrix diagonal", dm.get(0, 0), 0.0);
        close("matrix symmetric", dm.get(0, 1), dm.get(1, 0));
        close("matrix A-B", dm.get(0, 1), 0.25);
        check("matrix format mentions taxa", dm.format().contains("A") && dm.format().contains("0.250000"));

        // ---------- UPGMA on a known ultrametric matrix ----------
        // AB=0.2, CD=0.4, all cross pairs 0.6 -> ((A,B),(C,D)), root height 0.3
        DistanceMatrix ultra = new DistanceMatrix(List.of("A", "B", "C", "D"), new double[][]{
            {0, 0.2, 0.6, 0.6}, {0.2, 0, 0.6, 0.6}, {0.6, 0.6, 0, 0.4}, {0.6, 0.6, 0.4, 0}});
        TreeNode upgma = Upgma.build(ultra);
        check("upgma leaf set", upgma.leafNames().containsAll(List.of("A", "B", "C", "D")));
        check("upgma ultrametric", TreeStats.isUltrametric(upgma, 1e-9));
        close("upgma root height", upgma.height, 0.3);
        close("upgma cophenetic", TreeStats.copheneticCorrelation(upgma, ultra), 1.0);
        close("upgma max error", TreeStats.maxAbsError(upgma, ultra), 0.0);
        String upgmaNewick = Newick.write(upgma);
        check("upgma groups A,B", upgmaNewick.contains("(A:0.100000,B:0.100000)"));
        check("upgma groups C,D", upgmaNewick.contains("(C:0.200000,D:0.200000)"));

        // ---------- NJ on an additive matrix ----------
        // Tree ((A:1,B:2):3,C:4,D:5) unrooted gives the matrix below;
        // NJ must recover patristic distances exactly.
        DistanceMatrix additive = new DistanceMatrix(List.of("A", "B", "C", "D"), new double[][]{
            {0, 3, 8, 9}, {3, 0, 9, 10}, {8, 9, 0, 9}, {9, 10, 9, 0}});
        TreeNode nj = NeighborJoining.build(additive);
        close("nj max error on additive data", TreeStats.maxAbsError(nj, additive), 0.0);
        close("nj cophenetic on additive data", TreeStats.copheneticCorrelation(nj, additive), 1.0);
        check("nj not ultrametric here", !TreeStats.isUltrametric(nj, 1e-9));
        double[][] pat = TreeStats.patristic(nj, additive.names());
        close("nj patristic A-B", pat[0][1], 3.0);
        close("nj patristic B-D", pat[1][3], 10.0);

        // ---------- small trees ----------
        DistanceMatrix two = new DistanceMatrix(List.of("A", "B"),
            new double[][]{{0, 0.4}, {0.4, 0}});
        check("upgma two taxa", Newick.write(Upgma.build(two)).equals("(A:0.200000,B:0.200000);"));
        check("nj two taxa", Newick.write(NeighborJoining.build(two)).equals("(A:0.200000,B:0.200000);"));
        DistanceMatrix one = new DistanceMatrix(List.of("A"), new double[][]{{0}});
        check("upgma one taxon", Newick.write(Upgma.build(one)).equals("A;"));
        check("nj one taxon", Newick.write(NeighborJoining.build(one)).equals("A;"));
        DistanceMatrix three = new DistanceMatrix(List.of("A", "B", "C"),
            new double[][]{{0, 2, 4}, {2, 0, 4}, {4, 4, 0}});
        TreeNode nj3 = NeighborJoining.build(three);
        close("nj three taxa max error", TreeStats.maxAbsError(nj3, three), 0.0);

        // ---------- Newick round-trip ----------
        TreeNode parsed = Newick.parse("((A:0.100000,B:0.200000):0.300000,C:0.400000);");
        check("newick parse leaves", parsed.leafNames().equals(List.of("A", "B", "C")));
        check("newick round-trip", Newick.write(parsed)
            .equals("((A:0.100000,B:0.200000):0.300000,C:0.400000);"));
        TreeNode quoted = Newick.parse("('Homo sapiens':0.100000,Pan:0.200000);");
        check("newick quoted name", quoted.leafNames().get(0).equals("Homo sapiens"));
        check("newick quoted round-trip", Newick.write(quoted)
            .equals("('Homo sapiens':0.100000,Pan:0.200000);"));
        TreeNode rt = Newick.parse(Newick.write(nj));
        check("nj newick round-trip leaves", rt.leafNames().containsAll(List.of("A", "B", "C", "D")));
        close("nj newick round-trip length", rt.totalLength(), nj.totalLength());
        throws_("newick missing semicolon", () -> Newick.parse("(A:1,B:2)"));
        throws_("newick trailing junk", () -> Newick.parse("(A:1,B:2);x"));

        // ---------- ASCII rendering ----------
        String ascii = AsciiTree.render(upgma);
        check("ascii contains all leaves",
            ascii.contains("A [") && ascii.contains("B [") && ascii.contains("C [") && ascii.contains("D ["));
        check("ascii has root line", ascii.startsWith("(root)"));

        // ---------- end-to-end grouping on synthetic sequences ----------
        // Two tight pairs, far apart: both methods must pair A-B and C-D.
        Alignment pairs = FastaParser.parse(
            ">A\n" + "ACGT".repeat(10) + "\n>B\n" + "ACGT".repeat(9) + "ACGA\n"
            + ">C\n" + "ACGA".repeat(10) + "\n>D\n" + "ACGA".repeat(9) + "ACGG\n");
        for (DistanceModel model : DistanceModel.values()) {
            DistanceMatrix m = DistanceMatrix.fromAlignment(pairs, model);
            String u = Newick.write(Upgma.build(m));
            check("upgma pairs under " + model.label(), u.contains("A:") && u.indexOf("A:") < u.indexOf("C:"));
            TreeNode t = NeighborJoining.build(m);
            double[][] p = TreeStats.patristic(t, m.names());
            check("nj A closer to B than C under " + model.label(), p[0][1] < p[0][2]);
        }

        System.out.printf("Tests: %d passed, %d failed%n", passed, failed);
        if (failed > 0) System.exit(1);
    }
}
