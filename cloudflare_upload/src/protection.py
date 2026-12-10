import re


# The conditional upsert reserves quota atomically across concurrent Workers.
RESERVE_QUOTA = """
INSERT INTO upload_usage(day, uploads, bytes)
SELECT ?1, 1, ?2 WHERE ?2 <= ?4 AND ?3 >= 1
  AND (SELECT bytes FROM upload_storage_baseline WHERE id = 1)
      + (SELECT COALESCE(SUM(bytes), 0) FROM upload_usage) + ?2 <= ?5
ON CONFLICT(day) DO UPDATE SET
    uploads = upload_usage.uploads + 1,
    bytes = upload_usage.bytes + excluded.bytes
WHERE upload_usage.uploads < ?3
  AND upload_usage.bytes + excluded.bytes <= ?4
  AND (SELECT bytes FROM upload_storage_baseline WHERE id = 1)
      + (SELECT COALESCE(SUM(bytes), 0) FROM upload_usage) + ?2 <= ?5
RETURNING uploads, bytes
"""

MODIFICATION = r"(?:phospho|ac|ub|N[0-9]+H[0-9]+F[0-9]+S[0-9]+G[0-9]+)"
ANNOTATIONS = re.compile(r"\[" + MODIFICATION + r"(?:," + MODIFICATION + r")*\]")
SEQUENCE = re.compile(r"[A-Za-z*\-]+")


def validate_fasta(content: bytes) -> int:
    """Validate FASTA structure and ProteoformDB's inline PTM annotations."""
    try:
        text = content.decode("utf-8-sig")
    except UnicodeDecodeError:
        raise ValueError("FASTA must be UTF-8 text.") from None
    count = 0
    sequence_lines = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if len(line) == 1 or any(ord(ch) < 32 for ch in line):
                raise ValueError("Each FASTA header must contain a name.")
            if count:
                validate_sequence("".join(sequence_lines))
            count += 1
            sequence_lines = []
        else:
            if not count:
                raise ValueError("FASTA must begin with a > header.")
            sequence_lines.append(line)
    if not count:
        raise ValueError("FASTA must contain at least one record.")
    validate_sequence("".join(sequence_lines))
    return count


def validate_sequence(sequence: str):
    # Join wrapped lines before validating tags, which may cross line boundaries.
    plain_sequence = ANNOTATIONS.sub("", sequence)
    if not SEQUENCE.fullmatch(plain_sequence):
        raise ValueError("Each record needs a protein sequence with supported PTM tags.")
