"""Single-use retirement list for the pre-1.0 version migration."""

import datetime
import json
import os
import urllib.error
import urllib.request


RELEASES = {
    "gwflow-oncoanalyzer": {
        "0.12.0": "ea52d8d427762518b423d5a5ba7ce30b871e03fd42f20df081dabcc579f089fb",
        "0.11.0": "b9ab06d8440ab15ae34ddb9908797b0f5c938ad760893653b9091c717f855bcf",
        "0.10.0": "555b8f227707a39d27fd34ca83512e5b276718733ed436a68fac332b4d30485f",
        "0.9.0": "42f39c3bd2fd5d206ae178d2de346e7043212be94f75af87567988f0084cbc51",
        "0.8.0": "5768ea38ef1b7a79b2275e5f1186a39d04a610241ae9ffa5ca3e68bbcefa0a53",
        "0.7.0": "8c07d2f54976a15ac84fddcb13cbd762300a7ded9376a846ba913ebafe74a5d1"
    },
    "gwflow-hmftools-linx": {
        "0.3.0": "45a3818f691fe5a9e09a026994ac0fb033fe332c52948e931f1752e36c33f4cf",
        "0.2.0": "75eac2aa4bee2d001f379f57d31da83074c0c6fd015b72876b06e275c3e1365e"
    },
    "gwflow-hmftools-purple": {
        "0.4.0": "63eae2b795858c18f6c83551719ed842c424ce87fb044534ed239c5989c8e0d3",
        "0.3.0": "83767f5a968951544bfc15ccd9ebf8dbc7c03bc4a53fdaf645acb8435b59e2f7",
        "0.2.0": "69f7fb2c88e53bc75e1d0cfa3e6c2aa24279f0895594b3047b091342e64db6a1"
    }
}


class NoRedirect(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, *args):
        return None


def verify(url, filename, digest):
    try:
        with urllib.request.urlopen(url, timeout=30) as response:
            files = json.load(response)["distributions"]
    except urllib.error.HTTPError as error:
        if error.code == 404:
            return False
        raise
    if len(files) != 1 or files[0]["basename"] != "noarch/" + filename or (
        files[0]["sha256"] != digest or files[0]["labels"] != ["main"]
    ):
        raise RuntimeError(f"Unexpected release contents at {url}")
    return True


def retire():
    if datetime.datetime.now(datetime.UTC).date() > datetime.date(2026, 12, 28):
        raise RuntimeError("The migration window has ended")
    if os.environ.get("GITHUB_REF") != "refs/tags/v-maintenance-renumber-20261226":
        raise RuntimeError("Require the designated maintenance tag")
    token = os.environ["ANACONDA_API_TOKEN"]
    if not token:
        raise RuntimeError("Missing channel credential")
    opener = urllib.request.build_opener(NoRedirect)
    pending = []
    for package, versions in RELEASES.items():
        for version, digest in versions.items():
            url = f"https://api.anaconda.org/release/MOMA-AUH/{package}/{version}"
            filename = f"{package}-{version}-py_0.conda"
            if verify(url, filename, digest):
                pending.append((url, filename, digest))
            else:
                print("Already absent", filename)
    for url, filename, digest in pending:
        if not verify(url, filename, digest):
            raise RuntimeError(f"Unexpected change to {filename}")
        request = urllib.request.Request(url, method="DELETE", headers={"Authorization": "token " + token})
        with opener.open(request, timeout=30) as response:
            print("Retired", filename, response.status, flush=True)


if __name__ == "__main__":
    retire()
