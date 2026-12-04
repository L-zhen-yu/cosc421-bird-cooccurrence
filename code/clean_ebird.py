"""Stream local EBD into auditable species-presence tables (Python standard library)."""
import argparse
import collections
import csv
import datetime
import hashlib
import json
import math
from pathlib import Path
import shutil


def rows(path):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def write_csv(path, fields, records):
    with path.open("w", encoding="utf-8-sig", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="raise")
        writer.writeheader()
        writer.writerows(records)


def season(date):
    return "apr_may" if date[5:7] in ("04", "05") else "jun_jul"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    out = args.output
    if out.exists() and any(out.iterdir()):
        raise FileExistsError("Output directory must be empty")
    out.mkdir(parents=True, exist_ok=True)
    sampling, = args.source.glob("*_sampling.txt")
    observations = sampling.with_name(sampling.name.replace("_sampling.txt", ".txt"))
    stages = collections.Counter()
    eligible = {}
    for row in rows(sampling):
        stages["sampling_all"] += 1
        if row["COUNTY CODE"] != "CA-BC-CO":
            continue
        stages["sampling_region"] += 1
        date = row["OBSERVATION DATE"]
        try:
            parsed = datetime.date.fromisoformat(date)
        except ValueError:
            continue
        if not (2021 <= parsed.year <= 2025 and 4 <= parsed.month <= 7):
            continue
        stages["sampling_year_month"] += 1
        if row["ALL SPECIES REPORTED"] != "1":
            continue
        stages["sampling_complete"] += 1
        if row["PROTOCOL CODE"] not in ("P21", "P22"):
            continue
        stages["sampling_stationary_traveling"] += 1
        try:
            lat, lon = float(row["LATITUDE"]), float(row["LONGITUDE"])
            if not (math.isfinite(lat) and math.isfinite(lon) and -90 <= lat <= 90 and -180 <= lon <= 180):
                continue
        except ValueError:
            continue
        stages["sampling_valid_date_coordinates"] += 1
        sid = row["SAMPLING EVENT IDENTIFIER"]
        assert sid not in eligible, "Duplicate SED checklist ID"
        eligible[sid] = row

    # A single stream builds the parent-species registry and keeps only target rows.
    parents = {}
    target = []
    categories = collections.Counter()
    for row in rows(observations):
        stages["observations_all"] += 1
        if row["CATEGORY"] == "species":
            key = row["SCIENTIFIC NAME"]
            value = (row["COMMON NAME"], row["TAXON CONCEPT ID"])
            assert key not in parents or parents[key] == value, "Conflicting species taxonomy"
            parents[key] = value
        sid = row["SAMPLING EVENT IDENTIFIER"]
        if sid not in eligible:
            continue
        stages["observations_eligible_checklist"] += 1
        assert row["COUNTY CODE"] == "CA-BC-CO"
        assert row["OBSERVATION DATE"] == eligible[sid]["OBSERVATION DATE"]
        if row["APPROVED"].strip().lower() not in ("1", "accepted", "true"):
            stages["observations_not_approved"] += 1
            continue
        stages["observations_approved"] += 1
        categories[row["CATEGORY"]] += 1
        target.append((sid, row["CATEGORY"], row["SCIENTIFIC NAME"]))

    presence = collections.defaultdict(set)
    mappings = collections.Counter()
    rejected = collections.Counter()
    for sid, category, name in target:
        parent = name if category == "species" else " ".join(name.split()[:2])
        if category not in ("species", "issf", "form"):
            rejected[(category, name, "excluded_taxon_category")] += 1
            continue
        if parent not in parents:
            rejected[(category, name, "no_unambiguous_species_parent_in_export")] += 1
            continue
        mappings[(category, name, parent)] += 1
        stages["observations_resolved_to_species"] += 1
        presence[sid].add(parent)
    stages["checklist_species_pairs_before_shared_dedup"] = sum(map(len, presence.values()))

    # Keep one complete checklist per shared event, choosing most resolved species.
    # Never union different observers' species lists or sum their observation counts.
    grouped = collections.defaultdict(list)
    for sid, row in eligible.items():
        group = row["GROUP IDENTIFIER"]
        event = "group:" + group if group else "checklist:" + sid
        grouped[event].append(sid)
    representatives = {}
    dedup_map = []
    conflicts = []
    for event, members in sorted(grouped.items()):
        chosen = min(members, key=lambda sid: (-len(presence[sid]), sid))
        for field in ("OBSERVATION DATE", "LOCALITY ID", "PROTOCOL CODE", "DURATION MINUTES", "EFFORT DISTANCE KM"):
            values = sorted({eligible[sid][field] for sid in members})
            if len(values) > 1:
                conflicts.append({"event_id": event, "field": field, "values": " | ".join(values), "chosen_checklist_id": chosen})
        # Exclude ambiguous dates rather than silently assign a conflicting event.
        conflicting_date = len({eligible[sid]["OBSERVATION DATE"] for sid in members}) != 1
        if conflicting_date:
            stages["date_conflict_groups_excluded"] += 1
            stages["date_conflict_checklists_excluded"] += len(members)
        else:
            representatives[event] = chosen
        for sid in sorted(members):
            dedup_map.append({"source_checklist_id": sid, "source_date": eligible[sid]["OBSERVATION DATE"], "event_id": event, "representative_checklist_id": "" if conflicting_date else chosen, "kept": int(not conflicting_date and sid == chosen), "status": "excluded_date_conflict" if conflicting_date else ("kept" if sid == chosen else "shared_duplicate"), "resolved_species_count": len(presence[sid])})
    stages["independent_events"] = len(representatives)
    stages["shared_duplicate_checklists_removed"] = len(eligible) - stages["date_conflict_checklists_excluded"] - len(representatives)

    events = []
    occurrences = []
    for event, sid in sorted(representatives.items(), key=lambda pair: (eligible[pair[1]]["OBSERVATION DATE"], pair[0])):
        row = eligible[sid]
        base = {"event_id": event, "checklist_id": sid, "year": int(row["OBSERVATION DATE"][:4]), "season": season(row["OBSERVATION DATE"]), "observation_date": row["OBSERVATION DATE"]}
        events.append({**base, "county_code": row["COUNTY CODE"], "locality_id": row["LOCALITY ID"], "locality": row["LOCALITY"], "latitude": row["LATITUDE"], "longitude": row["LONGITUDE"], "start_time": row["TIME OBSERVATIONS STARTED"], "protocol": row["PROTOCOL NAME"], "duration_minutes": row["DURATION MINUTES"], "effort_distance_km": row["EFFORT DISTANCE KM"], "number_observers": row["NUMBER OBSERVERS"], "all_species_reported": 1, "group_id": row["GROUP IDENTIFIER"], "species_count": len(presence[sid])})
        for name in sorted(presence[sid]):
            common, taxon_id = parents[name]
            occurrences.append({**base, "species_id": taxon_id, "scientific_name": name, "common_name": common, "presence": 1})
    stages["final_species_presence_rows"] = len(occurrences)
    stages["final_species"] = len({x["species_id"] for x in occurrences})
    stages["events_without_retained_species"] = sum(x["species_count"] == 0 for x in events)

    event_fields = list(events[0])
    presence_fields = list(occurrences[0])
    write_csv(out / "checklists_all.csv", event_fields, events)
    write_csv(out / "species_presence_all.csv", presence_fields, occurrences)
    summary = []
    (out / "by_year").mkdir()
    for label in ("apr_may", "jun_jul"):
        ev = [x for x in events if x["season"] == label]
        obs = [x for x in occurrences if x["season"] == label]
        write_csv(out / f"checklists_{label}.csv", event_fields, ev)
        write_csv(out / f"species_presence_{label}.csv", presence_fields, obs)
        write_csv(out / f"preview_{label}_100.csv", presence_fields, obs[:100])
        for year in range(2021, 2026):
            es = [x for x in ev if x["year"] == year]
            os = [x for x in obs if x["year"] == year]
            write_csv(out / "by_year" / f"presence_{year}_{label}.csv", presence_fields, os)
            summary.append({"year": year, "season": label, "independent_events": len(es), "presence_rows": len(os), "species": len({x["species_id"] for x in os}), "localities": len({x["locality_id"] for x in es}), "zero_retained_species_events": sum(x["species_count"] == 0 for x in es)})
    write_csv(out / "summary_by_year_season.csv", list(summary[0]), summary)
    write_csv(out / "cleaning_counts.csv", ["stage", "count"], ({"stage": key, "count": value} for key, value in stages.items()))
    write_csv(out / "checklist_deduplication.csv", list(dedup_map[0]), dedup_map)
    write_csv(out / "shared_event_metadata_conflicts.csv", ["event_id", "field", "values", "chosen_checklist_id"], conflicts)
    write_csv(out / "taxonomy_mapping.csv", ["source_category", "source_scientific_name", "species_scientific_name", "source_rows"], ({"source_category": c, "source_scientific_name": n, "species_scientific_name": p, "source_rows": count} for (c, n, p), count in sorted(mappings.items())))
    write_csv(out / "excluded_taxa.csv", ["category", "scientific_name", "reason", "source_rows"], ({"category": c, "scientific_name": n, "reason": reason, "source_rows": count} for (c, n, reason), count in sorted(rejected.items())))
    write_csv(out / "species.csv", ["species_id", "scientific_name", "common_name", "checklist_frequency_count"], ({"species_id": parents[n][1], "scientific_name": n, "common_name": parents[n][0], "checklist_frequency_count": count} for n, count in sorted(collections.Counter(x["scientific_name"] for x in occurrences).items())))

    # Reopen the delivered tables and verify their relationships and constraints.
    with (out / "checklists_all.csv").open(encoding="utf-8-sig", newline="") as handle:
        saved_events = list(csv.DictReader(handle))
    event_ids = {x["event_id"] for x in saved_events}
    assert len(event_ids) == len(saved_events)
    assert all(x["county_code"] == "CA-BC-CO" and x["all_species_reported"] == "1" for x in saved_events)
    assert all(x["protocol"] in ("Stationary", "Traveling") for x in saved_events)
    pairs = set()
    counts = collections.Counter()
    with (out / "species_presence_all.csv").open(encoding="utf-8-sig", newline="") as handle:
        for x in csv.DictReader(handle):
            assert x["event_id"] in event_ids
            assert 2021 <= int(x["year"]) <= 2025
            assert 4 <= int(x["observation_date"][5:7]) <= 7
            assert season(x["observation_date"]) == x["season"]
            pair = (x["event_id"], x["species_id"])
            assert pair not in pairs
            pairs.add(pair)
            counts[x["event_id"]] += 1
    assert len(pairs) == len(occurrences)
    assert all(counts[x["event_id"]] == int(x["species_count"]) for x in saved_events)
    for name in ("recommended_citation.txt", "terms_of_use.txt"):
        shutil.copy2(args.source / name, out / name)
    manifest = {"source_files": [{"name": f.name, "bytes": f.stat().st_size, "sha256": hashlib.file_digest(f.open("rb"), "sha256").hexdigest()} for f in (sampling, observations)], "stages": dict(stages), "approved_categories": dict(categories), "validation": "passed", "shared_metadata_conflict_rows": len(conflicts), "output_csv_bytes": {f.name: f.stat().st_size for f in out.glob("*.csv")}}
    (out / "validation.json").write_text(json.dumps(manifest, indent=2), encoding="utf-8")
    print(json.dumps({"output": str(out), "stages": dict(stages), "summary": summary, "conflicts": len(conflicts)}, ensure_ascii=True, indent=2))


if __name__ == "__main__":
    main()
