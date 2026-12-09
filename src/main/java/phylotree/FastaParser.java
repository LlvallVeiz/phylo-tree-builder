package phylotree;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/**
 * Parser for aligned FASTA. Multi-line sequences, blank lines and CRLF are
 * accepted; sequences are upper-cased and U is normalised to T. The accepted
 * alphabet is ACGT, U, the IUPAC ambiguity codes, N and the gap '-'.
 * Ambiguous/gap sites are kept in the alignment but skipped pairwise when
 * distances are computed (pairwise deletion, see DistanceModel).
 */
public final class FastaParser {
    private static final String ALPHABET = "ACGTUNRYSWKMBDHV-";
    private FastaParser() {}

    public static Alignment parse(Path path) throws IOException {
        return parse(Files.readString(path));
    }

    public static Alignment parse(String text) {
        List<String> names = new ArrayList<>();
        List<String> seqs = new ArrayList<>();
        StringBuilder current = null;
        for (String raw : text.split("\\R")) {
            String line = raw.trim();
            if (line.isEmpty()) continue;
            if (line.startsWith(">")) {
                String header = line.substring(1).trim();
                if (header.isEmpty()) throw new IllegalArgumentException("empty FASTA header");
                // Taxon name is the first whitespace-delimited token, as in PHYLIP-style tools.
                names.add(header.split("\\s+")[0]);
                current = new StringBuilder();
                seqs.add(null); // placeholder, filled below via index tracking
                seqs.set(seqs.size() - 1, "");
            } else {
                if (current == null)
                    throw new IllegalArgumentException("sequence data before first '>' header");
                String cleaned = line.replaceAll("\\s+", "").toUpperCase().replace('U', 'T');
                for (char c : cleaned.toCharArray()) {
                    if (ALPHABET.indexOf(c) < 0)
                        throw new IllegalArgumentException("invalid character '" + c
                            + "' in sequence '" + names.get(names.size() - 1) + "'");
                }
                current.append(cleaned);
                seqs.set(seqs.size() - 1, current.toString());
            }
        }
        if (names.isEmpty()) throw new IllegalArgumentException("no FASTA records found");
        for (int i = 0; i < seqs.size(); i++)
            if (seqs.get(i).isEmpty())
                throw new IllegalArgumentException("record '" + names.get(i) + "' has no sequence");
        return new Alignment(names, seqs);
    }
}
