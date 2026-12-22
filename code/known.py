"""Did the frozen search find the plate-era outbursts already reported for its stars?"""

import pandas as pd
from astropy.time import Time

from archive import INPUTS, RESULTS, save
from search import stars

if __name__ == "__main__":
    known = pd.read_csv(INPUTS / "known_outbursts.csv").merge(stars[["Name", "key"]])
    coverage = pd.read_csv(RESULTS / "search_coverage.csv.gz")
    hits = pd.read_csv(RESULTS / "search_triggers.csv.gz").query("label == 0")
    members = pd.read_csv(RESULTS / "search_members.csv.gz").query("label == 0")
    members = members[members["mode"] == "all"]
    rows = []
    for k in known.itertuples():
        dates = Time([k.start, k.end]).jd
        inside = lambda d: d[(d.key == k.key) & d.date_jd.between(*dates)]
        limit = inside(coverage).limiting_mag_local
        rows.append(
            dict(
                Name=k.Name,
                reported=k.reported,
                plates=len(limit),
                deepest=limit.max(),
                passing_plates=" ".join(sorted(set(inside(hits).plate))),
                alert=len(inside(members)) > 0,
                source=k.source,
            )
        )
    d = pd.DataFrame(rows)
    save(d, "known_outbursts.csv")
    print(d.drop(columns="source").to_string(index=False))
