from __future__ import annotations

import pytest

from aga import mirror


class FakeS3:
    def __init__(self):
        self.objects: dict[str, tuple[bytes, dict]] = {}
        self.uploads = 0

    def get_paginator(self, name):
        s3 = self

        class Paginator:
            def paginate(self, Bucket, Prefix):
                yield {
                    "Contents": [
                        {"Key": k, "Size": len(b)}
                        for k, (b, _) in s3.objects.items()
                        if k.startswith(Prefix)
                    ]
                }

        return Paginator()

    def head_object(self, Bucket, Key):
        return {"Metadata": self.objects[Key][1]}

    def upload_file(self, path, bucket, key, ExtraArgs):
        self.uploads += 1
        with open(path, "rb") as fh:
            self.objects[key] = (fh.read(), ExtraArgs["Metadata"])

    def download_file(self, bucket, key, path):
        with open(path, "wb") as fh:
            fh.write(self.objects[key][0])


def quiet(*a, **k):
    pass


@pytest.fixture
def tree(tmp_path):
    done = tmp_path / "normalized" / "genes"
    done.mkdir(parents=True)
    (done / "genes.parquet").write_bytes(b"genes-v1")
    (done / "_SUCCESS.json").write_text("{}")
    half = tmp_path / "normalized" / "yap"
    half.mkdir()
    (half / "chrom=1.parquet").write_bytes(b"partial build")
    return tmp_path


def push(tree, s3):
    return mirror.push([tree / "normalized"], data_dir=tree, s3=s3, bucket="b", log=quiet)


def test_push_uploads_complete_outputs_only_and_is_idempotent(tree):
    s3 = FakeS3()
    assert push(tree, s3) == {"uploaded": 2, "unchanged": 0, "skipped_incomplete": 1}
    assert sorted(s3.objects) == [
        "derived/normalized/genes/_SUCCESS.json",
        "derived/normalized/genes/genes.parquet",
    ]
    assert push(tree, s3) == {"uploaded": 0, "unchanged": 2, "skipped_incomplete": 1}


def test_push_notices_changed_content_of_the_same_size(tree):
    s3 = FakeS3()
    push(tree, s3)
    (tree / "normalized" / "genes" / "genes.parquet").write_bytes(b"genes-v2")
    assert push(tree, s3)["uploaded"] == 1
    assert s3.objects["derived/normalized/genes/genes.parquet"][0] == b"genes-v2"


def test_pull_restores_a_deleted_cache_and_verifies_it(tree, tmp_path):
    s3 = FakeS3()
    push(tree, s3)
    fresh = tmp_path / "elsewhere"
    assert mirror.pull(data_dir=fresh, s3=s3, bucket="b", log=quiet)["downloaded"] == 2
    assert (fresh / "normalized" / "genes" / "genes.parquet").read_bytes() == b"genes-v1"
    assert mirror.pull(data_dir=fresh, s3=s3, bucket="b", log=quiet)["downloaded"] == 0
    key = "derived/normalized/genes/genes.parquet"
    s3.objects[key] = (b"corrupted", s3.objects[key][1])
    (fresh / "normalized" / "genes" / "genes.parquet").unlink()
    with pytest.raises(mirror.MirrorError, match="do not match"):
        mirror.pull(data_dir=fresh, s3=s3, bucket="b", log=quiet)
    assert not (fresh / "normalized" / "genes" / "genes.parquet").exists()
