#!/usr/bin/env python3
"""Minimal, secure Kaggle client via the REST API (www.kaggle.com/api/v1).

Why REST and not the official `kaggle` CLI/SDK: the modern SDK routes operations and token
*introspection* through api.kaggle.com, sending the token in the request BODY. A header-injecting
egress proxy (this cloud environment's network-secret mechanism) cannot rewrite bodies, so the SDK
can't authenticate here. The OLD REST API at www.kaggle.com/api/v1 authenticates with an
`Authorization: Bearer <token>` HEADER, which the proxy injects from the stored network secret — so
the token is never exposed in code, env vars or logs, yet every operation works.

No credentials live here: requests carry no Authorization header; the proxy adds the real Bearer
token for www.kaggle.com. Nothing to configure locally.

SAFETY: create_dataset() and push_kernel() default to PRIVATE. `public=True` is refused unless
`i_have_explicit_user_permission=True` is also passed — a guard so nothing is ever published without
the account owner's explicit, written go-ahead.
"""
from __future__ import annotations
import io
import json
import sys
import requests

BASE = "https://www.kaggle.com/api/v1"


class KaggleREST:
    def __init__(self, session: requests.Session | None = None):
        self.s = session or requests.Session()

    def _req(self, method: str, path: str, **kw):
        r = self.s.request(method, f"{BASE}{path}", timeout=60, **kw)
        ctype = r.headers.get("Content-Type", "")
        body = r.json() if ctype.startswith("application/json") else r.text
        if r.status_code == 401:
            raise PermissionError("Kaggle REST 401 — the proxy did not inject a valid token for www.kaggle.com")
        return r.status_code, body

    # ---- reads -------------------------------------------------------------------------------
    def list_datasets(self, search: str = "", page: int = 1, mine: bool = False, user: str = ""):
        p = {"page": page}
        if search:
            p["search"] = search
        if user:
            p["user"] = user
        if mine and not user:
            raise ValueError("Kaggle REST has no 'mine' filter; pass user=<your_kaggle_username>")
        return self._req("GET", "/datasets/list", params=p)

    def kernel_status(self, owner: str, slug: str):
        return self._req("GET", "/kernels/status", params={"userName": owner, "kernelSlug": slug})

    def kernel_output(self, owner: str, slug: str):
        return self._req("GET", "/kernels/output", params={"userName": owner, "kernelSlug": slug})

    def auth_check(self):
        """Prove authentication without creating anything: an empty create/new returns a field
        error (200/4xx) when authenticated, 401 when not."""
        code, body = self._req("POST", "/datasets/create/new",
                               json={}, headers={"Content-Type": "application/json"})
        ok = not (isinstance(body, dict) and body.get("code") == 401)
        return ok, code, body

    # ---- writes (private by default) --------------------------------------------------------
    def _guard_public(self, public: bool, ok: bool):
        if public and not ok:
            raise PermissionError(
                "Refusing to make this PUBLIC. Pass i_have_explicit_user_permission=True only after "
                "the account owner has explicitly, in writing, authorised publishing THIS item.")

    def create_dataset(self, folder_metadata: dict, public: bool = False,
                        i_have_explicit_user_permission: bool = False):
        """folder_metadata is the dataset-metadata JSON (title, id='owner/slug', resources...).
        Defaults to PRIVATE; see SAFETY in the module docstring."""
        self._guard_public(public, i_have_explicit_user_permission)
        folder_metadata = {**folder_metadata, "isPrivate": not public}
        return self._req("POST", "/datasets/create/new", json=folder_metadata,
                         headers={"Content-Type": "application/json"})

    def push_kernel(self, kernel_metadata: dict, public: bool = False,
                    i_have_explicit_user_permission: bool = False):
        """kernel_metadata is the kernel-metadata JSON (id='owner/slug', code, language, kernel_type,
        enable_gpu, ...). Defaults to PRIVATE."""
        self._guard_public(public, i_have_explicit_user_permission)
        kernel_metadata = {**kernel_metadata, "isPrivate": not public}
        return self._req("POST", "/kernels/push", json=kernel_metadata,
                         headers={"Content-Type": "application/json"})


if __name__ == "__main__":
    k = KaggleREST()
    ok, code, body = k.auth_check()
    print(f"auth_check: authenticated={ok} (HTTP {code}) — {json.dumps(body)[:120] if isinstance(body, dict) else str(body)[:120]}")
    code, ds = k.list_datasets(search="zebrafish", page=1)
    titles = [d.get("title") for d in ds][:5] if isinstance(ds, list) else ds
    print(f"list_datasets(search='zebrafish'): HTTP {code}, first titles: {titles}")
