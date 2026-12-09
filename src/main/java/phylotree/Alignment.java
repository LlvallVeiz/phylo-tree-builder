package phylotree;

import java.util.List;

/** An aligned set of sequences: every sequence has the same length. */
public record Alignment(List<String> names, List<String> sequences) {
    public Alignment {
        names = List.copyOf(names);
        sequences = List.copyOf(sequences);
        if (names.isEmpty()) throw new IllegalArgumentException("alignment is empty");
        if (names.size() != sequences.size())
            throw new IllegalArgumentException("names/sequences size mismatch");
        int len = sequences.get(0).length();
        if (len == 0) throw new IllegalArgumentException("sequences are empty");
        for (int i = 0; i < sequences.size(); i++) {
            if (sequences.get(i).length() != len)
                throw new IllegalArgumentException("sequence '" + names.get(i) + "' has length "
                    + sequences.get(i).length() + ", expected " + len + " (input must be aligned)");
        }
        if (names.stream().distinct().count() != names.size())
            throw new IllegalArgumentException("duplicate taxon names are not allowed");
    }
    public int taxa() { return names.size(); }
    public int sites() { return sequences.get(0).length(); }
}
