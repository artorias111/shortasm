use crate::kmer::Kmer;
use needletail::parse_fastx_file;
use std::collections::HashMap;

pub fn count_kmers(path: &str, k: usize) -> anyhow::Result<HashMap<Kmer, u32>> {
    let mut reader = parse_fastx_file(path)?;
    let mut counts = HashMap::new();
    while let Some(record) = reader.next() {
        let record = record?;
        let seq = record.seq();
        for window in seq.windows(k) {
            if let Some(kmer) = Kmer::from_bytes(window) {
                *counts.entry(kmer.canonical(k)).or_insert(0) += 1;
            }
        }
    }
    Ok(counts)
}

pub fn solid_kmers(counts: &HashMap<Kmer, u32>, min_count: u32) -> Vec<Kmer> {
    let mut solid = Vec::new();
    for (&kmer, &count) in counts {
        if count >= min_count {
            solid.push(kmer);
        }
    }
    solid.sort();
    solid
}

pub struct Graph {
    pub node_len: usize,
    pub out_edges: HashMap<Kmer, Vec<Kmer>>,
    pub in_edges: HashMap<Kmer, Vec<Kmer>>,
}

impl Graph {
    pub fn new(node_len: usize) -> Graph {
        Graph {
            node_len,
            out_edges: HashMap::new(),
            in_edges: HashMap::new(),
        }
    }

    pub fn add_kmer(&mut self, kmer: &[u8]) {
        let prefix = Kmer::from_bytes(&kmer[..kmer.len() - 1]).unwrap();
        let suffix = Kmer::from_bytes(&kmer[1..]).unwrap();
        self.out_edges.entry(prefix).or_default().push(suffix);
        self.in_edges.entry(suffix).or_default().push(prefix);
        self.out_edges.entry(suffix).or_default();
        self.in_edges.entry(prefix).or_default();
    }

    pub fn from_solid(solid: &[Kmer], k: usize) -> Graph {
        let mut graph = Graph::new(k - 1);
        for &kmer in solid {
            graph.add_kmer(kmer.decode(k).as_bytes());
            graph.add_kmer(kmer.revcomp(k).decode(k).as_bytes());
        }
        graph
    }

    pub fn nodes(&self) -> Vec<Kmer> {
        let mut nodes = Vec::new();
        for &node in self.out_edges.keys() {
            nodes.push(node);
        }
        nodes.sort();
        nodes
    }

    pub fn in_degree(&self, node: Kmer) -> usize {
        self.in_edges[&node].len()
    }

    pub fn out_degree(&self, node: Kmer) -> usize {
        self.out_edges[&node].len()
    }

    pub fn edge_count(&self) -> usize {
        let mut total = 0;
        for edges in self.out_edges.values() {
            total += edges.len();
        }
        total
    }

    pub fn remove_edge(&mut self, from: Kmer, to: Kmer) {
        let outs = self.out_edges.get_mut(&from).unwrap();
        if let Some(i) = outs.iter().position(|&x| x == to) {
            outs.remove(i);
        }
        let ins = self.in_edges.get_mut(&to).unwrap();
        if let Some(i) = ins.iter().position(|&x| x == from) {
            ins.remove(i);
        }
    }

    // a tip is a dead-end non-branching path of at most max_len edges hanging off a branch
    pub fn remove_tips(&mut self, max_len: usize) -> usize {
        let mut tip_edges = Vec::new();
        for node in self.nodes() {
            if self.out_degree(node) == 0 && self.in_degree(node) == 1 {
                tip_edges.extend(self.sink_tip(node, max_len));
            }
            if self.in_degree(node) == 0 && self.out_degree(node) == 1 {
                tip_edges.extend(self.source_tip(node, max_len));
            }
        }
        for &(from, to) in &tip_edges {
            self.remove_edge(from, to);
        }
        tip_edges.len()
    }

    fn sink_tip(&self, sink: Kmer, max_len: usize) -> Vec<(Kmer, Kmer)> {
        let mut path = Vec::new();
        let mut current = sink;
        while path.len() < max_len {
            let previous = self.in_edges[&current][0];
            path.push((previous, current));
            if self.out_degree(previous) > 1 {
                return path;
            }
            if self.in_degree(previous) != 1 {
                break;
            }
            current = previous;
        }
        Vec::new()
    }

    fn source_tip(&self, source: Kmer, max_len: usize) -> Vec<(Kmer, Kmer)> {
        let mut path = Vec::new();
        let mut current = source;
        while path.len() < max_len {
            let next = self.out_edges[&current][0];
            path.push((current, next));
            if self.in_degree(next) > 1 {
                return path;
            }
            if self.out_degree(next) != 1 {
                break;
            }
            current = next;
        }
        Vec::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn node(s: &str) -> Kmer {
        Kmer::from_bytes(s.as_bytes()).unwrap()
    }

    #[test]
    fn add_kmer_makes_one_edge() {
        let mut g = Graph::new(3);
        g.add_kmer(b"ACGT");
        assert_eq!(g.out_edges[&node("ACG")], vec![node("CGT")]);
        assert_eq!(g.in_edges[&node("CGT")], vec![node("ACG")]);
        assert_eq!(g.edge_count(), 1);
    }

    #[test]
    fn solid_filter() {
        let mut counts = HashMap::new();
        counts.insert(node("AAC"), 1);
        counts.insert(node("ACC"), 2);
        counts.insert(node("AGC"), 5);
        assert_eq!(solid_kmers(&counts, 2), vec![node("ACC"), node("AGC")]);
    }

    #[test]
    fn both_strands_are_mirrored() {
        let solid = vec![node("ACGTA").canonical(5), node("CGTAC").canonical(5)];
        let g = Graph::from_solid(&solid, 5);
        assert_eq!(g.edge_count(), 4);
        for v in g.nodes() {
            assert_eq!(g.in_degree(v), g.out_degree(v.revcomp(4)));
        }
    }

    #[test]
    fn short_tip_removed() {
        let mut g = Graph::new(3);
        for window in b"AACCGGTTAGC".windows(4) {
            g.add_kmer(window);
        }
        g.add_kmer(b"CGGA");
        g.add_kmer(b"GGAC");
        let removed = g.remove_tips(3);
        assert_eq!(removed, 2);
        assert_eq!(g.out_degree(node("CGG")), 1);
        assert_eq!(g.edge_count(), 8);
    }

    #[test]
    fn long_branch_kept() {
        let mut g = Graph::new(3);
        for window in b"AACCGGTTAGC".windows(4) {
            g.add_kmer(window);
        }
        for window in b"CGGACATCA".windows(4) {
            g.add_kmer(window);
        }
        assert_eq!(g.remove_tips(3), 0);
    }
}
