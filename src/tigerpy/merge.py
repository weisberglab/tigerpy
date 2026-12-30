"""Merge near-duplicate island calls — port of ``bin/merge.pl``.

The same island is usually found several times over: once from each side of
its integrase, and once per integrase when there are several.  Calls whose two
ends fall inside the same pair of crossover windows are one island; their
support counts are added and the best-supported variant represents the group.
"""

from __future__ import annotations

import logging
import math
import re
from dataclasses import dataclass, field
from pathlib import Path

log = logging.getLogger(__name__)

# Bases a call's end may fall outside the group's crossover window.
TOLERANCE = 10

# Above this comparative score a call is marked not positive.
COMP_CUTOFF = 3

_SCORE_RE = re.compile(
    r"(?:len|size)=([^;]+).*;side=(.).*delta_*int=(.*);foreign=(.*);"
    r"housekeep=(.*);hypoth=(.*);delta_GC=(.*);dinuc=([^;]+);"
)


def comparative_scores(
    length: float,
    delta_int: float,
    foreign: float,
    housekeep: float,
    hypoth: float,
    delta_gc: float,
    dinuc: float,
) -> tuple[float, float]:
    """The two logistic scores merge.pl attaches to every call."""
    comp = math.exp(
        -26.67594652
        + 4.05867565 * _log10(length)
        + 2.50735718 * _log10(delta_int)
        + 0.08897193 * foreign
        - 0.57223169 * housekeep
        - 8.13469540 * hypoth
        + 0.96718617 * _log10(abs(delta_gc) + 0.01)
        + 14.69015423 * dinuc
    )
    islander = math.exp(
        -48.9141549
        + 8.8517226 * _log10(length)
        + 1.1004900 * _log10(delta_int)
        + -0.6165349 * foreign
        + -0.1554525 * housekeep
        + -5.2098695 * hypoth
        + -1.0174611 * _log10(abs(delta_gc) + 0.01)
        + -32.4246985 * dinuc
    )
    return comp, islander


def _log10(value: float) -> float:
    return math.log10(value) if value > 0 else 0.0


@dataclass
class Call:
    dna: str
    source: str
    L: int
    R: int
    supp: float
    orient: str
    line: str
    side: str
    attrs: dict[str, str]
    comp_score: float
    islr_score: float
    positive: str
    piececount: int
    ends: list[dict]
    index: int = -1
    group: int | None = None
    rejected: bool = False
    overlap: int = 0


def parse_calls(path: Path) -> list[Call]:
    calls: list[Call] = []
    for raw in Path(path).read_text().splitlines():
        line = raw.rstrip("\n")
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) < 9:
            continue
        match = _SCORE_RE.search(line)
        if match is None:
            log.warning("merge: cannot read scores from a call; skipping it")
            continue
        try:
            values = [float(match.group(i)) for i in (1, 3, 4, 5, 6, 7, 8)]
        except ValueError:
            log.warning("merge: non-numeric score in a call; skipping it")
            continue
        comp, islr = comparative_scores(*values)
        attrs = {}
        for part in fields[8].split(";"):
            if "=" in part:
                key, value = part.split("=", 1)
                if value:
                    attrs[key] = value
        coord = attrs.get("coord", "")
        cm = re.match(r"^([^/]+)/(\d+)-(\d+)", coord)
        if cm is None:
            log.warning("merge: cannot parse coord %r; skipping", coord)
            continue
        piececount = 1
        ends = [
            {"dna": cm.group(1), "S": int(cm.group(2)), "E": int(cm.group(3)), "dir": 1},
            {"dna": cm.group(1), "S": int(cm.group(3)), "E": int(cm.group(2)), "dir": 1},
        ]
        cm2 = re.search(r"\+([^/]+)/(\d+)-(\d+)", coord)
        if cm2:
            ends[1] = {
                "dna": cm2.group(1),
                "E": int(cm2.group(2)),
                "S": int(cm2.group(3)),
                "dir": 1,
            }
            piececount = 2
        for end in ends:
            if end["S"] > end["E"] or (end["S"] == end["E"] and end["S"] == 1):
                end["dir"] = -1
        om = re.search(r"OL=(\d+)-(\d+);OR=(\d+)-(\d+);", fields[8])
        if om is None:
            log.warning("merge: no OL/OR on a call; skipping it")
            continue
        ends[0]["OL"], ends[0]["OR"] = int(om.group(1)), int(om.group(2))
        ends[1]["OL"], ends[1]["OR"] = int(om.group(3)), int(om.group(4))
        ends.sort(key=lambda e: (e["dna"], e["S"]))

        positive = "false" if comp >= COMP_CUTOFF else "true"
        calls.append(
            Call(
                dna=fields[0],
                source=fields[1],
                L=int(fields[3]),
                R=int(fields[4]),
                supp=float(fields[5]),
                orient=fields[6],
                line=line + f"positive={positive};",
                side=match.group(2),
                attrs=attrs,
                comp_score=comp,
                islr_score=islr,
                positive=positive,
                piececount=piececount,
                ends=ends,
            )
        )
    return calls


def merge_file(path: Path, kind: str, out_prefix: Path, nickname: str) -> Path:
    """Write ``<prefix>.<kind>.merge.gff`` and ``.nonoverlap.gff``.

    Returns the path of the non-overlapping file.
    """
    path = Path(path)
    merge_out = Path(f"{out_prefix}.{kind}.merge.gff")
    nov_out = Path(f"{out_prefix}.{kind}.nonoverlap.gff")
    if not path.exists():
        merge_out.write_text("")
        nov_out.write_text("")
        return nov_out

    calls = parse_calls(path)
    calls.sort(key=lambda c: -c.supp)
    for i, call in enumerate(calls):
        call.index = i

    groups: dict[int, dict] = {}
    for i, call in enumerate(calls):
        gp = call.group if call.group is not None else i
        if call.group is not None:
            group = groups[gp]
            _expand(group, call)
        else:
            call.group = gp
            groups[gp] = {
                "dna0": call.ends[0]["dna"],
                "E0": call.ends[0]["E"],
                "dir0": call.ends[0]["dir"],
                "OLL": call.ends[0]["OL"],
                "OLR": call.ends[0]["OR"],
                "dna1": call.ends[1]["dna"],
                "E1": call.ends[1]["E"],
                "dir1": call.ends[1]["dir"],
                "ORL": call.ends[1]["OL"],
                "ORR": call.ends[1]["OR"],
                "piececount": call.piececount,
                "members": set(),
            }
            group = groups[gp]
        group["members"].add(i)

        for j in range(i + 1, len(calls)):
            other = calls[j]
            group = groups[gp]
            if other.piececount != group["piececount"]:
                continue
            if (
                other.ends[0]["dna"] != group["dna0"]
                or other.ends[1]["dna"] != group["dna1"]
            ):
                continue
            if not (
                group["OLL"] - TOLERANCE <= other.ends[0]["S"] <= group["OLR"] + TOLERANCE
            ):
                continue
            if not (
                group["ORL"] - TOLERANCE <= other.ends[1]["S"] <= group["ORR"] + TOLERANCE
            ):
                continue
            if other.group is not None and other.group != gp and other.group in groups:
                good, bad = sorted((gp, other.group))
                for member in groups[bad]["members"]:
                    groups[good]["members"].add(member)
                    calls[member].group = good
                for key in ("OLL", "ORL"):
                    groups[good][key] = min(groups[good][key], groups[bad][key])
                for key in ("OLR", "ORR"):
                    groups[good][key] = max(groups[good][key], groups[bad][key])
                del groups[bad]
                gp = good
            _expand(groups[gp], other)
            groups[gp]["members"].add(j)
            other.group = gp

    for group in groups.values():
        if group["piececount"] == 1:
            middle = sorted(
                (group["OLL"], group["OLR"], group["ORL"], group["ORR"])
            )[1:3]
            group["spans"] = [[group["dna0"], middle[0], middle[1]]]
            continue
        spans = [
            [group["dna0"], group["OLR"], group["E0"]],
            [group["dna1"], group["E1"], group["ORL"]],
        ]
        if group["dir0"] < 0:
            spans[0][1], spans[0][2] = group["E0"], group["OLL"]
        if group["dir1"] > 0:
            spans[1][1], spans[1][2] = group["ORR"], group["E1"]
        group["spans"] = spans

    merged: list[dict] = []
    for i, call in enumerate(calls):
        group = groups[call.group]
        _record_variants(group, call)
        if call.rejected:
            continue
        support: dict[str, dict] = {}
        support[f"{call.attrs.get('int','')}{call.side}"] = {"call": call, "supp": call.supp}
        for other in calls[i + 1 :]:
            if other.rejected or other.group != call.group:
                continue
            _record_variants(group, other)
            other.rejected = True
            cat = f"{other.attrs.get('int','')}{other.side}"
            entry = support.get(cat)
            if entry is None:
                support[cat] = {"call": other, "supp": other.supp}
            else:
                entry["supp"] += other.supp
        top = max(support.values(), key=lambda e: e["supp"])
        best: Call = top["call"]
        line = re.sub(
            r"^((?:\S+\t){5})(\S+)", lambda m: m.group(1) + _num(top["supp"]), best.line
        )
        record = {
            "call": best,
            "line": line,
            "supp": top["supp"],
            "group": call.group,
            "comp_score": best.comp_score,
            "islr_score": best.islr_score,
            "brief": best.attrs.get("brief", ""),
            "overlap": 0,
        }
        for key in ("islander", "brief", "context", "IS"):
            values = sorted(
                group.setdefault(key, {}), key=lambda v: -group[key][v]
            )
            record[key + "s"] = ",".join(v.replace(",", "/") for v in values).strip(",")
        merged.append(record)

    merged.sort(key=lambda r: -r["supp"])
    serials: dict[str, int] = {}
    merge_lines: list[str] = []
    nov_lines: list[str] = []
    for index, record in enumerate(merged):
        line = record["line"]
        line = re.sub(
            r"FPscore=[^;]+",
            f"islrScore={_num(record['islr_score'])};compScore={_num(record['comp_score'])}",
            line,
        )
        if re.match(r"^,|,$|,,", record.get("ISs", "")):
            line = re.sub(r"IS=[^;]+", "IS=", line)
        brief = record["brief"]
        bm = re.match(r"^(\d+)\.(.*)$", brief)
        if bm is None:
            log.warning("merge: cannot parse brief %r", brief)
            continue
        length, brief = bm.group(1), bm.group(2)
        brief = brief.strip("|").replace("|HYP", "").replace("HYP|", "")
        brief = re.sub(r"^(.)\|..+", r"\1", brief)
        brief = re.sub(r"^..+\|(.)$", r"\1", brief)
        name = f"{nickname}.{length}.{brief}"
        serials[name] = serials.get(name, 0) + 1
        if serials[name] > 1:
            name += f".{serials[name]}"
        line = line.replace("brief=", f"ID={name};brief=", 1)
        group = groups[record["group"]]
        line = line.replace(
            ";OL=",
            f";end0={group['dna0']},{group['dir0']},{group['OLL']}..{group['OLR']};"
            f"end1={group['dna1']},{group['dir1']},{group['ORL']}..{group['ORR']};OL=",
            1,
        )
        if record["overlap"]:
            merge_lines.append(line + "status=overlapped;")
            continue
        line += "status=nonoverlap;"
        merge_lines.append(line)
        for span in group["spans"]:
            dna, L, R = span
            for other in merged[index + 1 :]:
                for span2 in groups[other["group"]]["spans"]:
                    dna2, L2, R2 = span2
                    if dna != dna2 or R < L2 or R2 < L:
                        continue
                    bounds = sorted((L, R, L2, R2))[1:3]
                    other["overlap"] = bounds[1] - bounds[0]
        nov_lines.append(line)

    merge_out.write_text("".join(l + "\n" for l in merge_lines))
    nov_out.write_text("".join(l + "\n" for l in nov_lines))
    log.info(
        "%d calls merged into %d groups, %d non-overlapping",
        len(calls),
        len(groups),
        len(nov_lines),
    )
    return nov_out


def _expand(group: dict, call: Call) -> None:
    group["OLL"] = min(group["OLL"], call.ends[0]["OL"])
    group["OLR"] = max(group["OLR"], call.ends[0]["OR"])
    group["ORL"] = min(group["ORL"], call.ends[1]["OL"])
    group["ORR"] = max(group["ORR"], call.ends[1]["OR"])


def _record_variants(group: dict, call: Call) -> None:
    for key in ("islander", "brief", "context", "IS"):
        value = call.attrs.get(key, "")
        if key == "IS":
            value = re.sub(r"q[12],", "", value)
            value = re.sub(r",score:[0-9]+", "", value)
        bucket = group.setdefault(key, {})
        bucket[value] = bucket.get(value, 0) + 1


def _num(value) -> str:
    if isinstance(value, int):
        return str(value)
    if float(value) == int(value):
        return str(int(value))
    return repr(float(value))
