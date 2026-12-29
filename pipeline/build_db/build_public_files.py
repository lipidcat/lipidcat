"""Copy the release for the public: the same data, but no names of internal files.

Input : ref_db/tables/*, ref_db/libraries/*, ref_db/lipid_cat_<version>.sqlite
Output: webapp/release/ (same file names, not in Git). The web app packs these files as downloads.

- A raw file is given as a run code, STD_RUN_01 ... Codes and files are listed in public_run_codes.tsv
  (internal, never copied to release/). A file keeps its code in all later versions.
- Working files named in notes are replaced by plain words.
- The SQLite file does not say how the release was built.

build_web_bundle.py uses the same functions: the app and the downloads show the same text.
release/check.json is written last. With it, webapp/scripts/prepare-public.mjs sees that the public
files are complete, and that they and the app data were made from the present ref_db.

Usage: python pipeline/build_db/build_public_files.py
"""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import sqlite3
import tempfile
from contextlib import closing
from functools import lru_cache
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pyarrow.types as pt

ROOT = Path(__file__).resolve().parents[2]
REF = ROOT / "ref_db"
OUT = ROOT / "webapp/release"
CODES = Path(__file__).resolve().with_name("public_run_codes.tsv")

RAW_FILE = re.compile(r"(?:Pos|Neg)_[A-Za-z0-9-]+_MS[12]_[A-Za-z0-9_-]+\.d\b")
PLAIN_WORDS = {
    " in tier2_l2a_and_lipid_triage.csv": "",
    "Bruker_UBQ_Eppendorf_CorningGlass_MSMS_Plan.xlsx": "the MS/MS target list",
    " in ref_db/": "",
}
NOT_PUBLIC = ["baseline_git_commit", "build_mode"]  # keys of library_metadata

# What a file, a raw file or a folder of this project looks like: nothing of this may be left.
# prepare-public.mjs uses the same pattern, so only what Python and JavaScript both understand.
INTERNAL = re.compile(
    r"[\w㐀-鿿)-]{2}\.(?:d|raw|mzML|mzXML|wiff2?|csv|tsv|xlsx?|docx?|pptx?|pdf|parquet|json|sqlite|db"
    r"|py|ipynb|txt|md|sh|html?|msp|mgf|zip|gz)\b"
    r"|(?:Pos|Neg)_[A-Za-z0-9-]+_MS[12]_"
    r"|\b[A-Za-z]:\\"
    r"|\b(?:raw_data|processed_data|target_lists|ref_db|admin|pipeline)[\\/]", re.IGNORECASE)


def is_text(kind: pa.DataType) -> bool:
    return pt.is_string(kind) or pt.is_large_string(kind)


def is_number(kind: pa.DataType) -> bool:
    return any(test(kind) for test in (pt.is_integer, pt.is_floating, pt.is_decimal, pt.is_boolean, pt.is_temporal, pt.is_null))


@lru_cache(maxsize=1)
def run_codes() -> dict[str, str]:
    """Raw file name -> code. Listed files keep their code, new files get the next numbers."""
    codes: dict[str, str] = {}
    if CODES.exists():
        for line in CODES.read_text(encoding="utf-8").splitlines():
            code, name = line.split("\t")
            codes[name] = code
    names: set[str] = set()
    for file in sorted((REF / "tables").glob("*.parquet")):
        table = pq.read_table(file)
        for i, field in enumerate(table.schema):
            if is_text(field.type):
                for value in table.column(i).unique().to_pylist():
                    names.update(RAW_FILE.findall(value or ""))
    last = max((int(code.rsplit("_", 1)[1]) for code in codes.values()), default=0)
    for number, name in enumerate(sorted(names - codes.keys()), last + 1):
        codes[name] = f"STD_RUN_{number:02d}"
    if len(set(codes.values())) != len(codes):
        raise SystemExit(f"{CODES.name}: two files have the same code")
    return codes


def codes_text() -> str:
    return "".join(f"{code}\t{name}\n" for name, code in run_codes().items())


def code_of(raw_file: re.Match[str]) -> str:
    if (name := raw_file.group()) not in run_codes():
        raise SystemExit(f"{name}: no run code, because no Parquet file in ref_db/tables names it")
    return run_codes()[name]


def public_text(text: str) -> str:
    for name, words in PLAIN_WORDS.items():
        text = text.replace(name, words)
    return RAW_FILE.sub(code_of, text)


def check(text: str, where: str) -> str:
    if left := INTERNAL.search(text):
        raise SystemExit(f"{where}: internal name left: ...{text[max(0, left.start() - 60):left.end() + 20]}...\n"
                         f"Add it to PLAIN_WORDS in {Path(__file__).name}.")
    return text


def sources() -> list[Path]:
    files = [*(REF / "tables").iterdir(), *(REF / "libraries").iterdir(), *REF.glob("lipid_cat_v*.sqlite")]
    return sorted((f for f in files if f.is_file()), key=lambda f: f.relative_to(REF).as_posix())


def fingerprint() -> str:
    """Changes with every file of the release and with the rules in this script.

    prepare-public.mjs calculates the same value (independent of private run-code map).
    """
    total = hashlib.sha256()
    for file in [*sources(), Path(__file__).resolve()]:
        data = file.read_bytes()
        if file.suffix not in (".parquet", ".sqlite"):
            data = data.replace(b"\r\n", b"\n")  # Git may change the line ends of text files
        total.update(f"{file.name} {hashlib.sha256(data).hexdigest()}\n".encode())
    return total.hexdigest()


def text_file(src: Path, dst: Path) -> None:
    dst.write_bytes(check(public_text(src.read_bytes().decode("utf-8")), src.name).encode("utf-8"))


def parquet_file(src: Path, dst: Path) -> None:
    table = pq.read_table(src)
    for i, field in enumerate(table.schema):
        where = f"{src.name}, column {field.name}"
        if is_text(field.type):
            old = table.column(i).to_pylist()
            new = [v if v is None else check(public_text(v), where) for v in old]
            if new != old:
                table = table.set_column(i, field, pa.array(new, type=field.type))
        elif not is_number(field.type):
            raise SystemExit(f"{where}: texts of type {field.type} are not checked. Save the column as plain text.")
    pq.write_table(table, dst, compression="snappy", version="2.6")


def sqlite_file(src: Path, dst: Path) -> None:
    with tempfile.TemporaryDirectory() as folder:  # a copy that is not clean yet must never lie in release/
        work = Path(folder) / src.name
        shutil.copyfile(src, work)
        with closing(sqlite3.connect(work)) as db:
            db.executemany("DELETE FROM library_metadata WHERE key=?", [(key,) for key in NOT_PUBLIC])
            for table, sql in db.execute("SELECT tbl_name, sql FROM sqlite_master WHERE sql IS NOT NULL").fetchall():
                check(sql, f"{src.name}, structure of {table}")
            for (table,) in db.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall():
                for column in [row[1] for row in db.execute(f'PRAGMA table_info("{table}")')]:
                    where = f"{src.name}, {table}.{column}"
                    if db.execute(f'SELECT 1 FROM "{table}" WHERE typeof("{column}")=\'blob\' LIMIT 1').fetchone():
                        raise SystemExit(f"{where}: binary values are not checked. Save the column as plain text.")
                    values = db.execute(f'SELECT DISTINCT "{column}" FROM "{table}" WHERE typeof("{column}")=\'text\'')
                    for (old,) in values.fetchall():
                        new = check(public_text(old), where)
                        if new != old:
                            db.execute(f'UPDATE "{table}" SET "{column}"=? WHERE "{column}"=?', (new, old))
            db.commit()
            db.execute("VACUUM")  # otherwise the old text stays in unused parts of the file
            (state,) = db.execute("PRAGMA integrity_check").fetchone()
        if state != "ok" or RAW_FILE.search(work.read_bytes().decode("latin-1")):
            raise SystemExit(f"{src.name}: the copy is damaged or not clean ({state})")
        shutil.copyfile(work, dst)


def main() -> None:
    kinds = {".csv": text_file, ".msp": text_file, ".mgf": text_file, ".parquet": parquet_file, ".sqlite": sqlite_file}
    (OUT / "check.json").unlink(missing_ok=True)  # until the end, release/ does not count as complete
    shutil.rmtree(OUT, ignore_errors=True)
    files = sources()
    for src in files:
        if src.suffix not in kinds:
            raise SystemExit(f"{src.relative_to(ROOT)}: this kind of file is not checked")
        dst = OUT / src.relative_to(REF)
        dst.parent.mkdir(parents=True, exist_ok=True)
        kinds[src.suffix](src, dst)
    if codes := codes_text():
        CODES.write_text(codes, encoding="utf-8", newline="\n")
    (OUT / "check.json").write_text(json.dumps({"source": fingerprint(), "internal": INTERNAL.pattern}), encoding="utf-8")
    print(f"{OUT.relative_to(ROOT)}: {len(files)} files, {len(run_codes())} raw files given as run codes")


if __name__ == "__main__":
    main()
