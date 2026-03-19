from __future__ import annotations

import argparse
import sys
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

#Подключает парсер FASTQ из ДЗ1; добавляет корень проекта в sys.path при запуске из bio_inf_2
ROOT_DIR = Path(__file__).resolve().parents[1]
if str(ROOT_DIR) not in sys.path:
    sys.path.append(str(ROOT_DIR))

from bio_inf_1.bio_inf import iter_fastq

#Читает fasta-файл и возвращает список нуклеотидных последовательностей
def read_fasta(path: str) -> list[str]:
    sequences = []
    current = []
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if current:
                    sequences.append("".join(current))
                    current = []
            else:
                current.append(line)
        if current:
            sequences.append("".join(current))
    return sequences


#Читает fastq-файл через парсер из ДЗ1 и возвращает список последовательностей
def read_fastq(path: str) -> list[str]:
    return [seq for seq, _ in iter_fastq(Path(path))]


#Выбирает нужный парсер по расширению файла
def read_sequences(path: str) -> list[str]:
    lower_path = path.lower()
    if lower_path.endswith((".fa", ".fasta", ".fna", ".fa.txt", ".fasta.txt", ".fna.txt")):
        return read_fasta(path)
    if lower_path.endswith((".fq", ".fastq", ".fq.txt", ".fastq.txt")):
        return read_fastq(path)
    raise ValueError("Неизвестный формат файла: ожидается fasta/fna/fa или fastq/fq")


@dataclass
class Edge:
    src: str
    dst: str
    seq: str
    cov: float
    length_k1: int


#Граф де Брейна: вершины — k-меры, ребра — (k+1)-меры с покрытием
class DeBruijnGraph:
    def __init__(self, k: int):
        if k <= 0:
            raise ValueError("k должен быть положительным")
        self.k = k
        self.edges: dict[tuple[str, str], Edge] = {}
        self.out_adj: dict[str, set[str]] = defaultdict(set)
        self.in_adj: dict[str, set[str]] = defaultdict(set)
        self.nodes: set[str] = set()

    def add_k1mer(self, k1mer: str) -> None:
        if len(k1mer) != self.k + 1:
            return
        src = k1mer[:-1]
        dst = k1mer[1:]
        key = (src, dst)
        self.nodes.add(src)
        self.nodes.add(dst)
        self.out_adj[src].add(dst)
        self.in_adj[dst].add(src)
        if key in self.edges:
            self.edges[key].cov += 1
        else:
            self.edges[key] = Edge(src=src, dst=dst, seq=k1mer, cov=1, length_k1=1)

    def add_sequence(self, sequence: str) -> None:
        if len(sequence) < self.k + 1:
            return
        for idx in range(len(sequence) - self.k):
            self.add_k1mer(sequence[idx:idx + self.k + 1])

    @classmethod
    def from_sequences(cls, sequences: Iterable[str], k: int) -> "DeBruijnGraph":
        graph = cls(k)
        for sequence in sequences:
            graph.add_sequence(sequence.strip().upper())
        return graph

    def indeg(self, node: str) -> int:
        return len(self.in_adj[node])

    def outdeg(self, node: str) -> int:
        return len(self.out_adj[node])

    def remove_edge(self, src: str, dst: str) -> None:
        if (src, dst) not in self.edges:
            return
        del self.edges[(src, dst)]
        if dst in self.out_adj[src]:
            self.out_adj[src].remove(dst)
        if src in self.in_adj[dst]:
            self.in_adj[dst].remove(src)

    def remove_isolated_nodes(self) -> None:
        to_remove = [node for node in self.nodes if self.indeg(node) == 0 and self.outdeg(node) == 0]
        for node in to_remove:
            self.nodes.remove(node)
            self.in_adj.pop(node, None)
            self.out_adj.pop(node, None)

    #Удаляет ребра с покрытием ниже порога
    def clean_low_coverage_edges(self, min_cov: int) -> None:
        if min_cov <= 1:
            return
        for (src, dst), edge in list(self.edges.items()):
            if edge.cov < min_cov:
                self.remove_edge(src, dst)
        self.remove_isolated_nodes()

    #Удаляет короткие тупиковые ветви
    def clean_short_tips(self, max_tip_k1: int) -> None:
        to_delete: set[tuple[str, str]] = set()
        for start in list(self.nodes):
            if self.indeg(start) == 0 and self.outdeg(start) == 1:
                path = []
                current = start
                total_len = 0
                while self.outdeg(current) == 1:
                    nxt = next(iter(self.out_adj[current]))
                    if (current, nxt) not in self.edges:
                        break
                    path.append((current, nxt))
                    total_len += self.edges[(current, nxt)].length_k1
                    current = nxt
                    if self.indeg(current) != 1 or self.outdeg(current) != 1:
                        break
                if total_len <= max_tip_k1 and self.indeg(current) >= 1:
                    to_delete.update(path)
        for end in list(self.nodes):
            if self.outdeg(end) == 0 and self.indeg(end) == 1:
                path = []
                current = end
                total_len = 0
                while self.indeg(current) == 1:
                    prev = next(iter(self.in_adj[current]))
                    if (prev, current) not in self.edges:
                        break
                    path.append((prev, current))
                    total_len += self.edges[(prev, current)].length_k1
                    current = prev
                    if self.indeg(current) != 1 or self.outdeg(current) != 1:
                        break
                if total_len <= max_tip_k1 and self.outdeg(current) >= 1:
                    to_delete.update(path)
        for src, dst in to_delete:
            self.remove_edge(src, dst)
        self.remove_isolated_nodes()

    #Строит сжатый граф де Брейна
    def compress(self) -> "CompressedDBG":
        visited: set[tuple[str, str]] = set()
        compressed = CompressedDBG(self.k)

        def extend_path(start_src: str, start_dst: str) -> Edge:
            start_edge = self.edges[(start_src, start_dst)]
            seq = start_edge.seq
            cov_sum = start_edge.cov
            len_sum = start_edge.length_k1
            src = start_src
            dst = start_dst
            visited.add((src, dst))
            while self.indeg(dst) == 1 and self.outdeg(dst) == 1:
                nxt = next(iter(self.out_adj[dst]))
                if (dst, nxt) in visited:
                    break
                edge_next = self.edges[(dst, nxt)]
                seq += edge_next.seq[-1]
                cov_sum += edge_next.cov
                len_sum += edge_next.length_k1
                src, dst = dst, nxt
                visited.add((src, dst))
            avg_cov = cov_sum / len_sum if len_sum > 0 else 0.0
            return Edge(start_src, dst, seq, avg_cov, len_sum)
        for src in list(self.nodes):
            if self.outdeg(src) == 0:
                continue
            if not (self.indeg(src) == 1 and self.outdeg(src) == 1):
                for dst in list(self.out_adj[src]):
                    if (src, dst) not in visited:
                        compressed.add_edge_obj(extend_path(src, dst))
        for src, dst in list(self.edges.keys()):
            if (src, dst) in visited:
                continue
            compressed.add_edge_obj(extend_path(src, dst))
        return compressed

    def stats(self) -> dict[str, int]:
        return {
            "nodes": len(self.nodes),
            "edges": len(self.edges),
        }


#Сжатый граф де Брейна: каждое ребро хранит целый линейный участок
class CompressedDBG:
    def __init__(self, k: int):
        self.k = k
        self.edges: list[Edge] = []
        self.nodes: set[str] = set()
        self.out_adj: dict[str, list[int]] = defaultdict(list)
        self.in_adj: dict[str, list[int]] = defaultdict(list)

    def add_edge_obj(self, edge: Edge) -> None:
        idx = len(self.edges)
        self.edges.append(edge)
        self.nodes.add(edge.src)
        self.nodes.add(edge.dst)
        self.out_adj[edge.src].append(idx)
        self.in_adj[edge.dst].append(idx)

    def contigs(self) -> list[str]:
        return [edge.seq for edge in self.edges]

    #Сохраняет контиги в fasta
    def save_fasta(self, path: str, prefix: str = "contig") -> None:
        with open(path, "w", encoding="utf-8") as f:
            for idx, edge in enumerate(self.edges, 1):
                header = f">{prefix}_{idx} len={len(edge.seq)} cov={edge.cov:.3f} k1={edge.length_k1}"
                f.write(header + "\n")
                sequence = edge.seq
                width = 80
                for i in range(0, len(sequence), width):
                    f.write(sequence[i:i + width] + "\n")

    #Сохраняет граф в gfa
    def save_gfa(self, path: str) -> None:
        segment_names = [f"s{i + 1}" for i in range(len(self.edges))]
        with open(path, "w", encoding="utf-8") as f:
            f.write("H\tVN:Z:1.0\n")
            for idx, edge in enumerate(self.edges):
                name = segment_names[idx]
                f.write(f"S\t{name}\t{edge.seq}\tKC:i:{edge.length_k1}\tDP:f:{edge.cov:.3f}\n")
            starts_at = defaultdict(list)
            ends_at = defaultdict(list)
            for idx, edge in enumerate(self.edges):
                starts_at[edge.src].append(idx)
                ends_at[edge.dst].append(idx)
            overlap = f"{self.k - 1}M"
            seen = set()
            for middle in self.nodes:
                lefts = ends_at[middle]
                rights = starts_at[middle]
                for left_idx in lefts:
                    for right_idx in rights:
                        if left_idx == right_idx:
                            continue
                        key = (left_idx, right_idx)
                        if key in seen:
                            continue
                        seen.add(key)
                        f.write(f"L\t{segment_names[left_idx]}\t+\t{segment_names[right_idx]}\t+\t{overlap}\n")

    def stats(self) -> dict[str, int]:
        return {
            "nodes": len(self.nodes),
            "edges": len(self.edges),
            "contigs": len(self.edges),
        }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="De Bruijn graph assembler for FASTA/FASTQ")
    parser.add_argument("input", help="Input FASTA/FASTQ file")
    parser.add_argument("-k", type=int, required=True, help="k-mer size")
    parser.add_argument("--contigs", default="contigs.fasta", help="Output contigs FASTA")
    parser.add_argument("--gfa", default="graph.gfa", help="Output GFA file")
    parser.add_argument("--min-cov", type=int, default=1, help="Remove edges with coverage < min_cov")
    parser.add_argument("--max-tip", type=int, default=0, help="Remove tip paths of total length <= max_tip (in number of (k+1)-mers)")
    args = parser.parse_args()

    path = args.input
    sequences = read_sequences(path)
    dbg = DeBruijnGraph.from_sequences(sequences, args.k)

    if args.min_cov > 1:
        dbg.clean_low_coverage_edges(min_cov=args.min_cov)
    if args.max_tip > 0:
        dbg.clean_short_tips(max_tip_k1=args.max_tip)

    cdbg = dbg.compress()
    cdbg.save_fasta(args.contigs)
    cdbg.save_gfa(args.gfa)

    dbg_stats = dbg.stats()
    cdbg_stats = cdbg.stats()

    print("Task 1")
    print(f"DBG nodes: {dbg_stats['nodes']}")
    print(f"DBG edges: {dbg_stats['edges']}")
    print()
    print("Task 2")
    print(f"Compressed nodes: {cdbg_stats['nodes']}")
    print(f"Compressed edges: {cdbg_stats['edges']}")
    print(f"Contigs: {cdbg_stats['contigs']}")
    print()
    print("Task 3")
    print(f"Saved contigs: {args.contigs}")
    print(f"Saved graph: {args.gfa}")
