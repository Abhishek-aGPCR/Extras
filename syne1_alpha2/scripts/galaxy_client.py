#!/usr/bin/env python3
"""Durable, proxy-safe client for usegalaxy.eu (BioBlend).

AUTH THROUGH THE EGRESS PROXY
-----------------------------
This cloud environment stores the real usegalaxy.eu API key as a *network secret*
bound to host `usegalaxy.eu`, header `x-api-key`. The egress proxy injects the real
key into the `x-api-key` HEADER of every request to usegalaxy.eu. BioBlend 1.9 sends
the API key in exactly that header (galaxyclient.py: `self.json_headers["x-api-key"]`),
so we hand BioBlend a DUMMY placeholder key and the proxy swaps it for the real one.
The real key never lives in code, env vars, history, or logs.

STORAGE DISCIPLINE (per user)
-----------------------------
All heavy intermediates (FASTQ, BAM, MD trajectories) go to the **scratch** object
store (~2 TB, temporary); only final useful outputs are copied to permanent storage
and committed to git. `scratch_object_store_id()` resolves the scratch store id; set
a history's preferred object store with `set_history_objectstore()` before running.

Usage:
    from galaxy_client import GX
    gx = GX()                      # connects (dummy key; proxy injects real)
    gx.whoami()
    tid = gx.latest_tool("rna_star")
    h = gx.new_history("atlas-SRRxxxx")
    gx.set_history_objectstore(h["id"], gx.scratch_object_store_id())
"""
from __future__ import annotations
import time
from typing import Any
from bioblend.galaxy import GalaxyInstance

URL = "https://usegalaxy.eu"
# Placeholder only. The proxy replaces the x-api-key header value for usegalaxy.eu.
DUMMY_KEY = "proxy-injects-real-usegalaxy-key"

# Object-store name hints the user specified (scratch = temporary ~2 TB; permanent = keep).
SCRATCH_HINTS = ("scratch",)
PERMANENT_HINTS = ("files38", "freiburg", "permanent")


class GX:
    def __init__(self, url: str = URL, key: str = DUMMY_KEY):
        self.gi = GalaxyInstance(url, key=key)
        self.url = url

    # ---- low-level ----------------------------------------------------------
    def _get(self, path: str, params: dict | None = None):
        return self.gi.make_get_request(self.gi.url + path, params=params).json()

    def whoami(self) -> dict:
        u = self.gi.users.get_current_user()
        return {"username": u.get("username"), "id": u.get("id"),
                "quota": u.get("quota"), "quota_pct": u.get("quota_percent")}

    # ---- tools --------------------------------------------------------------
    def latest_tool(self, needle: str) -> str:
        """Return the newest tool id whose id/name contains `needle` (case-insensitive)."""
        hits = []
        for t in self.gi.tools.get_tools():
            tid = t.get("id") or ""
            if needle.lower() in tid.lower() or needle.lower() in (t.get("name") or "").lower():
                hits.append(tid)
        if not hits:
            raise LookupError(f"no tool matching {needle!r}")
        # tool ids end in a version; lexical max of the version suffix is a good-enough "latest"
        return sorted(hits, key=lambda i: i.split("/")[-1])[-1]

    def tool_versions(self, needle: str) -> list[str]:
        return sorted({t.get("id") for t in self.gi.tools.get_tools()
                       if needle.lower() in (t.get("id") or "").lower()})

    # ---- object stores ------------------------------------------------------
    def object_stores(self) -> list[dict]:
        try:
            return self._get("/object_stores", params={"selectable": "true"})
        except Exception:
            return self._get("/object_store", params={"selectable": "true"})

    def _match_store(self, hints) -> str | None:
        for s in self.object_stores():
            blob = " ".join(str(s.get(k, "")) for k in ("object_store_id", "id", "name", "description")).lower()
            if any(h in blob for h in hints):
                return s.get("object_store_id") or s.get("id")
        return None

    def scratch_object_store_id(self) -> str | None:
        return self._match_store(SCRATCH_HINTS)

    def permanent_object_store_id(self) -> str | None:
        return self._match_store(PERMANENT_HINTS)

    # ---- histories ----------------------------------------------------------
    def new_history(self, name: str) -> dict:
        return self.gi.histories.create_history(name=name)

    def set_history_objectstore(self, history_id: str, object_store_id: str | None):
        if not object_store_id:
            return None
        return self.gi.histories.update_history(history_id, preferred_object_store_id=object_store_id)

    # ---- run + wait ---------------------------------------------------------
    def run_tool(self, history_id: str, tool_id: str, inputs: dict) -> dict:
        return self.gi.tools.run_tool(history_id, tool_id, inputs)

    def wait(self, dataset_or_job_id: str, kind: str = "job", poll: int = 20, timeout: int = 36000) -> str:
        """Block until a job/dataset reaches a terminal state; return the state."""
        t0 = time.time()
        while True:
            if kind == "job":
                st = self.gi.jobs.show_job(dataset_or_job_id).get("state")
            else:
                st = self.gi.datasets.show_dataset(dataset_or_job_id).get("state")
            if st in ("ok", "error", "deleted", "discarded", "failed"):
                return st
            if time.time() - t0 > timeout:
                return f"timeout:{st}"
            time.sleep(poll)


if __name__ == "__main__":
    gx = GX()
    me = gx.whoami()
    print(f"connected: user={me['username']} quota={me['quota']} ({me['quota_pct']}%)")
    print("scratch object store:", gx.scratch_object_store_id())
    print("permanent object store:", gx.permanent_object_store_id())
