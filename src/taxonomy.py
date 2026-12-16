from __future__ import annotations

import json
import subprocess
import time
import urllib.parse
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from src.net_utils import force_ipv4, urlopen_ipv4

force_ipv4()

TAXDUMP_URL = "https://ftp.ncbi.nlm.nih.gov/pub/taxonomy/taxdump.tar.gz"
EUKARYOTA_TAXID = 2759

SUPERGROUPS: list[tuple[int, str]] = [
    (33154, "Opisthokonta"),
    (33090, "Viridiplantae"),
    (2698737, "Sar"),
    (554915, "Amoebozoa"),
    (2611352, "Discoba"),
    (2611341, "Metamonada"),
    (2763, "Rhodophyta"),
    (2608109, "Haptista"),
    (3027, "Cryptophyceae"),
    (38254, "Glaucocystophyceae"),
]
SUPERGROUP_MAP = dict(SUPERGROUPS)


@dataclass(frozen=True)
class TaxonLineage:
    taxid: int
    species_taxid: int
    species_name: str
    organism_name: str
    supergroup: str
    kingdom: str
    phylum: str
    class_name: str
    order_name: str
    family_name: str
    genus_name: str


def ensure_taxdump(cache_dir: Path) -> Path:
    taxdump_dir = cache_dir / "taxdump"
    taxdump_dir.mkdir(parents=True, exist_ok=True)
    needed = [taxdump_dir / "nodes.dmp", taxdump_dir / "names.dmp", taxdump_dir / "merged.dmp"]
    if all(p.exists() and p.stat().st_size > 0 for p in needed):
        return taxdump_dir

    tar_path = taxdump_dir / "taxdump.tar.gz"
    if not tar_path.exists() or tar_path.stat().st_size == 0:
        subprocess.run(["curl", "-4", "-fsSL", TAXDUMP_URL, "-o", str(tar_path)], check=True)
    subprocess.run(
        ["tar", "-xzf", str(tar_path), "-C", str(taxdump_dir), "nodes.dmp", "names.dmp", "merged.dmp"],
        check=True,
    )
    return taxdump_dir


class TaxonomyDB:
    def __init__(self, cache_dir: Path) -> None:
        self.taxdump_dir = ensure_taxdump(cache_dir)
        self.parent: dict[int, int] = {}
        self.rank: dict[int, str] = {}
        self.children: dict[int, list[int]] = defaultdict(list)
        self.sci_name: dict[int, str] = {}
        self.name_to_taxid: dict[str, int] = {}
        self.merged: dict[int, int] = {}
        self._subtree_size: dict[int, int] | None = None
        self._last_entrez_call = 0.0
        self._load()

    def _load(self) -> None:
        with (self.taxdump_dir / "merged.dmp").open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 2 and parts[0] and parts[1]:
                    self.merged[int(parts[0])] = int(parts[1])

        with (self.taxdump_dir / "nodes.dmp").open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) >= 3:
                    tid = int(parts[0])
                    pid = int(parts[1])
                    rk = parts[2]
                    self.parent[tid] = pid
                    self.rank[tid] = rk
                    if tid != pid:
                        self.children[pid].append(tid)

        sci_keys: set[str] = set()
        with (self.taxdump_dir / "names.dmp").open("r", encoding="utf-8") as fh:
            for line in fh:
                parts = [p.strip() for p in line.split("|")]
                if len(parts) < 4:
                    continue
                tid = int(parts[0])
                name_txt = parts[1]
                name_cls = parts[3]
                key = name_txt.lower()
                if not key:
                    continue

                if name_cls == "scientific name":
                    self.sci_name[tid] = name_txt
                    if key not in self.name_to_taxid or key not in sci_keys:
                        self.name_to_taxid[key] = tid
                    elif not self.is_eukaryote(self.name_to_taxid[key]) and self.is_eukaryote(tid):
                        self.name_to_taxid[key] = tid
                    sci_keys.add(key)
                elif key not in sci_keys:
                    if key not in self.name_to_taxid:
                        self.name_to_taxid[key] = tid
                    elif not self.is_eukaryote(self.name_to_taxid[key]) and self.is_eukaryote(tid):
                        self.name_to_taxid[key] = tid

    def get_taxid_by_name(self, name: str) -> int | None:
        key = name.strip().lower()
        if not key:
            return None
        if key in self.name_to_taxid:
            return self.name_to_taxid[key]
        parts = key.split()
        if len(parts) > 2 and parts[1] not in ("sp.", "cf.", "aff.", "nr."):
            for n in (3, 2):
                if len(parts) > n:
                    cand = " ".join(parts[:n])
                    tid = self.name_to_taxid.get(cand)
                    if tid is not None and self.is_eukaryote(tid):
                        return tid
        return None

    def resolve_taxid(self, taxid: int) -> int:
        seen: set[int] = set()
        curr = taxid
        while curr in self.merged and curr not in seen:
            seen.add(curr)
            curr = self.merged[curr]
        return curr

    @lru_cache(maxsize=200000)
    def is_in_taxid(self, taxid: int, ancestor_taxid: int) -> bool:
        curr = self.resolve_taxid(taxid)
        if curr == ancestor_taxid:
            return True
        visited: set[int] = set()
        while curr in self.parent and curr not in visited:
            if curr == ancestor_taxid:
                return True
            visited.add(curr)
            nxt = self.parent[curr]
            if nxt == curr:
                break
            curr = nxt
        return curr == ancestor_taxid

    def is_eukaryote(self, taxid: int) -> bool:
        return self.is_in_taxid(taxid, EUKARYOTA_TAXID)

    @lru_cache(maxsize=200000)
    def get_lineage(self, taxid: int) -> TaxonLineage:
        curr = self.resolve_taxid(taxid)
        organism_name = self.sci_name.get(curr, f"taxid:{curr}")

        chain: list[tuple[int, str]] = []
        visited: set[int] = set()
        node = curr
        while node in self.parent and node not in visited:
            visited.add(node)
            chain.append((node, self.rank.get(node, "no rank")))
            p = self.parent[node]
            if p == node:
                break
            node = p

        by_rank: dict[str, tuple[int, str]] = {}
        supergroup = "Other_Eukaryota"
        for tid, rk in chain:
            if rk not in by_rank:
                by_rank[rk] = (tid, self.sci_name.get(tid, f"taxid:{tid}"))
            if supergroup == "Other_Eukaryota" and tid in SUPERGROUP_MAP:
                supergroup = SUPERGROUP_MAP[tid]

        if "species" in by_rank:
            species_taxid, species_name = by_rank["species"]
        else:
            species_taxid, species_name = curr, organism_name

        kingdom = by_rank["kingdom"][1] if "kingdom" in by_rank else f"Unassigned_kingdom ({supergroup})"
        class_name = by_rank["class"][1] if "class" in by_rank else ""
        order_name = by_rank["order"][1] if "order" in by_rank else ""
        family_name = by_rank["family"][1] if "family" in by_rank else ""
        genus_name = by_rank["genus"][1] if "genus" in by_rank else ""

        if "phylum" in by_rank:
            phylum = by_rank["phylum"][1]
        else:
            fallback = class_name or order_name
            if not fallback:
                # Pick highest named clade below Eukaryota (and below supergroup if possible)
                euk_idx = next((i for i, (t, _) in enumerate(chain) if t == EUKARYOTA_TAXID), len(chain))
                below_euk = chain[:euk_idx]
                for tid, rk in reversed(below_euk):
                    if tid != curr and tid not in SUPERGROUP_MAP:
                        nm = self.sci_name.get(tid, "")
                        if nm:
                            fallback = nm
                            break
            if not fallback:
                fallback = supergroup
            phylum = f"Unassigned_phylum [{fallback}]"

        return TaxonLineage(
            taxid=curr,
            species_taxid=species_taxid,
            species_name=species_name,
            organism_name=organism_name,
            supergroup=supergroup,
            kingdom=kingdom,
            phylum=phylum,
            class_name=class_name,
            order_name=order_name,
            family_name=family_name,
            genus_name=genus_name,
        )

    def _ensure_subtree_sizes(self) -> dict[int, int]:
        if self._subtree_size is not None:
            return self._subtree_size
        sizes: dict[int, int] = {}
        # Iterative post-order traversal from root 1
        stack: list[tuple[int, bool]] = [(1, False)]
        while stack:
            node, visited = stack.pop()
            if visited:
                sizes[node] = 1 + sum(sizes.get(ch, 1) for ch in self.children.get(node, ()))
            else:
                stack.append((node, True))
                for ch in self.children.get(node, ()):
                    stack.append((ch, False))
        self._subtree_size = sizes
        return sizes

    def subtree_size(self, taxid: int) -> int:
        return self._ensure_subtree_sizes().get(taxid, 1)

    def entrez_refseq_count(self, entrez_query: str) -> int:
        term = f"({entrez_query}) AND srcdb_refseq[PROP]"
        params = urllib.parse.urlencode(
            {
                "db": "protein",
                "term": term,
                "retmode": "json",
                "rettype": "count",
            }
        )
        url = f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?{params}"
        elapsed = time.time() - self._last_entrez_call
        if elapsed < 0.45:
            time.sleep(0.45 - elapsed)
        self._last_entrez_call = time.time()
        try:
            payload = json.loads(urlopen_ipv4(url, timeout=20).decode("utf-8"))
            return int(payload["esearchresult"]["count"])
        except Exception:
            return 0

    def find_split_children(
        self,
        include_taxid: int,
        exclude_taxids: tuple[int, ...] = (),
        max_children: int = 5,
    ) -> list[int]:
        """Find top RefSeq-populated MECE descendant TaxIDs under include_taxid."""
        excl_set = set(exclude_taxids)
        # Start with direct children excluding any excluded subtrees
        candidates = [c for c in self.children.get(include_taxid, []) if c not in excl_set]
        if not candidates:
            return []

        # Drill past single dominant unranked/clade nodes so we don't pick a wrapper containing >75% of the subtree
        for _ in range(8):
            if not candidates:
                break
            scored = sorted(candidates, key=self.subtree_size, reverse=True)
            top = scored[0]
            total_sz = sum(self.subtree_size(c) for c in scored)
            top_sz = self.subtree_size(top)
            top_children = [c for c in self.children.get(top, []) if c not in excl_set]
            # Expand if top dominates (>= 70% of candidates or fewer than 4 candidates total) and has sub-branches
            if top_children and (top_sz > 0.70 * max(1, total_sz) or len(candidates) < max_children):
                candidates = [c for c in candidates if c != top] + top_children
            else:
                break

        # Also skip any candidate that is an ancestor of all/some excludes? That's fine:
        # its child slice will inherit only the excludes inside it.
        top_candidates = sorted(candidates, key=self.subtree_size, reverse=True)[:12]
        if len(top_candidates) <= 1:
            return top_candidates

        counted: list[tuple[int, int]] = []
        for cid in top_candidates:
            sub_excl = [e for e in exclude_taxids if self.is_in_taxid(e, cid)]
            q = f"txid{cid}[ORGN]" + "".join(f" NOT txid{e}[ORGN]" for e in sub_excl)
            cnt = self.entrez_refseq_count(q)
            if cnt > 0:
                counted.append((cnt, cid))

        if not counted:
            return top_candidates[:max_children]

        counted.sort(reverse=True)
        return [cid for _, cid in counted[:max_children]]
