"""Shared inclusion boundaries and deterministic graph grouping."""

from collections import defaultdict, deque


def contact_summary(distances, cutoff, fraction_min):
    count = sum(float(distance) < cutoff for distance in distances)
    fraction = count / len(distances)
    return count, fraction, fraction >= fraction_min


def filter_flags(row, criteria):
    resolution = row["resolution_A"]
    flags = {
        "pass_length": row["peptide_length"] <= criteria["peptide_length_max"],
        "pass_xrd": row["experimental_method"] == criteria["experimental_method"],
        "pass_resolution": resolution is not None and 0 < resolution <= criteria["resolution_inclusive_max_A"],
        "pass_cys": not (row["peptide_type"] == "linear" and criteria["linear_require_cys_free_full_entity"]
                         and row["full_peptide_entity_contains_cys"]),
        "pass_contact": row["peptide_type"] != "cyclic" or row["contact_80pct_lt5A"],
    }
    return flags


def same_uniprot(first, second):
    if not all(chain["uniprot_ids"] for chain in first["chains"] + second["chains"]):
        return False
    a = {value for chain in first["chains"] for value in chain["uniprot_ids"]}
    b = {value for chain in second["chains"] for value in chain["uniprot_ids"]}
    return bool(a) and a == b


def components(record_ids, edges):
    adjacency = {record_id: set() for record_id in record_ids}
    for edge in edges:
        a, b = edge["record_a"], edge["record_b"]
        adjacency[a].add(b)
        adjacency[b].add(a)
    remaining, groups = set(record_ids), []
    while remaining:
        root = min(remaining)
        remaining.remove(root)
        group, queue = [], [root]
        while queue:
            node = queue.pop()
            group.append(node)
            neighbors = adjacency[node] & remaining
            remaining.difference_update(neighbors)
            queue.extend(sorted(neighbors, reverse=True))
        groups.append(sorted(group))
    return groups


def representative_key(row):
    return (row["resolution_A"], -row["receptor_backbone_completeness"],
            -row["receptor_coordinate_coverage"], row["record_id"])


def annotate_groups(rows, edges, criteria):
    by_id = {row["record_id"]: row for row in rows}
    edges = [edge for edge in edges
             if by_id[edge["record_a"]]["peptide_type"] == by_id[edge["record_b"]]["peptide_type"]]
    adjacency = defaultdict(list)
    for edge in edges:
        adjacency[edge["record_a"]].append((edge["record_b"], edge))
        adjacency[edge["record_b"]].append((edge["record_a"], edge))
    outputs = {}
    group_counts = defaultdict(int)
    for members in components(by_id, edges):
        peptide_type = by_id[members[0]]["peptide_type"]
        group_counts[peptide_type] += 1
        flags = {key: filter_flags(by_id[key], criteria) for key in members}
        eligible = [key for key in members if all(flags[key].values())]
        representative = min(eligible, key=lambda key: representative_key(by_id[key])) if eligible else ""
        root = representative or members[0]
        parents, queue = {root: ("", {})}, deque([root])
        while queue:
            node = queue.popleft()
            for neighbor, edge in sorted(adjacency[node], key=lambda item: item[0]):
                if neighbor not in parents:
                    parents[neighbor] = (node, edge)
                    queue.append(neighbor)
        for key in members:
            parent, edge = parents[key]
            hard_pass = all(flags[key].values())
            selected = key == representative
            outputs[key] = {
                **by_id[key], **flags[key], "passes_hard_filters": hard_pass,
                "peptide_length_max": criteria["peptide_length_max"],
                "resolution_le_A": criteria["resolution_inclusive_max_A"],
                "contact_distance_lt_A": criteria["contact_distance_exclusive_max_A"],
                "cyclic_contact_fraction_min": criteria["cyclic_contact_fraction_min"],
                "sequence_identity_min": criteria["sequence_identity_min"],
                "tm_score_gt": criteria["tm_score_exclusive_min"],
                "group_id": f"{peptide_type}_G{group_counts[peptide_type]:03d}", "group_size": len(members),
                "group_eligible_count": len(eligible), "representative_id": representative,
                "group_parent_id": parent, "group_parent_basis": edge.get("basis", ""),
                "sequence_identity_to_parent": edge.get("sequence_identity", ""),
                "tm_score_to_parent": edge.get("tm_score", ""),
                "selected": selected,
                "selection_status": "selected" if selected else "nonrepresentative" if hard_pass else "excluded_by_criteria",
                "exclusion_reasons": ";".join(name.removeprefix("pass_") for name, passed in flags[key].items() if not passed),
            }
    return [outputs[row["record_id"]] for row in rows]
