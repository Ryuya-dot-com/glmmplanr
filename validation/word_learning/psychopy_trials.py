"""Check the native PsychoPy importer and trial loop with simulated key presses."""
from pathlib import Path
import json
from psychopy import data

for root in [Path("wave-1"), Path("wave-2")]:
    folder = root / "psychopy"
    expected = json.loads((root / "driver.json").read_text(encoding="utf-8"))
    records = []
    for slot in data.importConditions(str(folder / "manifest.csv")):
        rows = data.importConditions(str(folder / slot["file"]))
        trials = data.TrialHandler(rows, nReps=1, method="sequential", autoLog=False)
        for row in trials:
            target = expected[len(records)]
            assert row["subj_id"] == slot["subj_id"] and "correct_response" not in row
            assert row["stimulus"] == target["stimulus"]
            record = {}
            for key in ("schedule_id", "trial_id", "item_id", "cell_id",
                        "subj_id", "trial_position", "first_look"):
                assert row[key] == target[key]
                record[key] = str(row[key])
            trials.addData("response", target["response"])
            record["response"] = str(trials.data["response"][trials.thisIndex, 0])
            records.append(record)
    assert len(records) == len(expected)
    (root / "psychopy-records.json").write_text(json.dumps(records), encoding="utf-8")
    print(root, "PsychoPy", len(records))
