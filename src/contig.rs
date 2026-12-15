use crate::graph::Graph;
use crate::kmer::Kmer;
use std::collections::{HashMap, HashSet};
use std::fs::File;
use std::io::{BufWriter, Write};

fn is_one_in_one_out(g: &Graph, node: Kmer) -> bool {
    g.in_degree(node) == 1 && g.out_degree(node) == 1
}

pub fn maximal_non_branching_paths(g: &Graph) -> Vec<Vec<Kmer>> {
    let mut paths = Vec::new();
    let mut used = HashSet::new();
    let nodes = g.nodes();

    for &v in &nodes {
        if is_one_in_one_out(g, v) {
            continue;
        }
        for &w in &g.out_edges[&v] {
            let mut path = vec![v, w];
            let mut current = w;
            while is_one_in_one_out(g, current) {
                used.insert(current);
                current = g.out_edges[&current][0];
                path.push(current);
            }
            paths.push(path);
        }
    }

    for &v in &nodes {
        if !is_one_in_one_out(g, v) || used.contains(&v) {
            continue;
        }
        let mut cycle = vec![v];
        used.insert(v);
        let mut current = g.out_edges[&v][0];
        while current != v {
            cycle.push(current);
            used.insert(current);
            current = g.out_edges[&current][0];
        }
        cycle.push(v);
        paths.push(cycle);
    }

    paths
}

// every path has a reverse complement twin in the two-strand graph, keep the first one seen
pub fn drop_rc_duplicates(paths: Vec<Vec<Kmer>>, node_len: usize) -> Vec<Vec<Kmer>> {
    let mut kept = Vec::new();
    let mut kept_edges = HashSet::new();
    for path in paths {
        let first_rc_edge = (path[1].revcomp(node_len), path[0].revcomp(node_len));
        if kept_edges.contains(&first_rc_edge) {
            continue;
        }
        for i in 0..path.len() - 1 {
            kept_edges.insert((path[i], path[i + 1]));
        }
        kept.push(path);
    }
    kept
}

pub fn path_to_seq(path: &[Kmer], node_len: usize) -> String {
    let mut seq = path[0].decode(node_len);
    for node in &path[1..] {
        let s = node.decode(node_len);
        seq.push_str(&s[node_len - 1..]);
    }
    seq
}

#[allow(dead_code)]
pub fn eulerian_path(g: &Graph) -> Vec<Kmer> {
    let nodes = g.nodes();
    let mut start = nodes[0];
    for &v in &nodes {
        if g.out_degree(v) == g.in_degree(v) + 1 {
            start = v;
            break;
        }
    }

    let mut remaining: HashMap<Kmer, Vec<Kmer>> = g.out_edges.clone();
    let mut stack = vec![start];
    let mut path = Vec::new();
    while let Some(&v) = stack.last() {
        match remaining.get_mut(&v).unwrap().pop() {
            Some(w) => stack.push(w),
            None => {
                path.push(v);
                stack.pop();
            }
        }
    }
    path.reverse();
    path
}

pub fn n50(lengths: &[usize]) -> usize {
    let mut sorted = lengths.to_vec();
    sorted.sort();
    sorted.reverse();
    let mut total = 0;
    for &len in &sorted {
        total += len;
    }
    let mut running = 0;
    for &len in &sorted {
        running += len;
        if running * 2 >= total {
            return len;
        }
    }
    0
}

pub fn write_fasta(contigs: &[String], path: &str) -> anyhow::Result<()> {
    let mut out = BufWriter::new(File::create(path)?);
    for (i, seq) in contigs.iter().enumerate() {
        writeln!(out, ">contig_{} len={}", i + 1, seq.len())?;
        writeln!(out, "{seq}")?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn graph_from(kmers: &[&str]) -> Graph {
        let mut g = Graph::new(kmers[0].len() - 1);
        for kmer in kmers {
            g.add_kmer(kmer.as_bytes());
        }
        g
    }

    fn contigs(g: &Graph) -> Vec<String> {
        let mut seqs = Vec::new();
        for path in maximal_non_branching_paths(g) {
            seqs.push(path_to_seq(&path, g.node_len));
        }
        seqs.sort();
        seqs
    }

    #[test]
    fn string_reconstruction_course_example() {
        let g = graph_from(&["CTTA", "ACCA", "TACC", "GGCT", "GCTT", "TTAC"]);
        let path = eulerian_path(&g);
        assert_eq!(path_to_seq(&path, 3), "GGCTTACCA");
    }

    #[test]
    fn contig_generation_course_example() {
        let g = graph_from(&["ATG", "ATG", "TGT", "TGG", "CAT", "GGA", "GAT", "AGA"]);
        assert_eq!(
            contigs(&g),
            vec!["AGA", "ATG", "ATG", "CAT", "GAT", "TGGA", "TGT"]
        );
    }

    #[test]
    fn isolated_cycle_is_a_contig() {
        let g = graph_from(&["ACG", "CGT", "GTA", "TAC"]);
        assert_eq!(contigs(&g), vec!["ACGTAC"]);
    }

    #[test]
    fn two_strand_genome_gives_one_contig() {
        let genome = b"GATTCCAGTAGCTTACGGATCAAGTCCTAGGCATTGACG";
        let k = 11;
        let mut solid = Vec::new();
        for window in genome.windows(k) {
            solid.push(Kmer::from_bytes(window).unwrap().canonical(k));
        }
        solid.sort();
        let g = Graph::from_solid(&solid, k);

        let paths = drop_rc_duplicates(maximal_non_branching_paths(&g), k - 1);
        assert_eq!(paths.len(), 1);

        let seq = path_to_seq(&paths[0], k - 1);
        let genome_rc = "CGTCAATGCCTAGGACTTGATCCGTAAGCTACTGGAATC";
        assert!(seq.as_bytes() == genome || seq == genome_rc);
    }

    #[test]
    fn n50_basic() {
        assert_eq!(n50(&[2, 3, 4, 5, 6, 7, 8, 9, 10]), 8);
        assert_eq!(n50(&[]), 0);
    }
}
