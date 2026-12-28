from dataclasses import dataclass


@dataclass(frozen=True)
class AssembledRecord:
    record_id: str
    meta: dict
    results: dict
    molecules: list
    provenance: dict
    # Arguments of get_record_id other than trajectory_id, to recompute
    # record_id if the database already holds a structure under another ID.
    # None if record_id does not depend on the structures.
    record_id_inputs: dict | None = None
