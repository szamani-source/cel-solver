# 0196: Every code file names its author and carries its dates

Date: 2026-12-26. Status: accepted (Sia's request of 2026-12-26: their name, Sia Zamani, as the author in the code, with
the date, before release 2.3.0).

## Decision

- `CITATION.cff` holds the author's name, the version and its date. It is the only place to edit them.
- Every code file (C++, Python, shell, JavaScript, CSS; 604 files) has one line at its head:
  `Author: Sia Zamani, first version 2026-11-19, celFoam 2.3.0 of 2026-12-26`. The first date is the day the file was added
  to git, also if it was renamed since. `tools/author_stamp.py` writes the lines; `--date YYYY-MM-DD` sets the date of the
  version.
- `README.md`, the start page of the manual and the notes of the current release name author, version and date too; the
  same tool renews them.
- celFoam and `celVoidCheck` print version, date and author as the first line after OpenFOAM's header, so the log of a run
  says what made it. `celfoam version` prints them too.
- Third-party files (KaTeX in the manual) are left alone. The input files of the tutorials have no line: they are templates
  for a user's own case.

The line says who the author is. It is not a copyright notice; the licence stays GPL-3.0 (decision 0003).

## Consequences

`tests/test_author_stamp.sh` fails if a code file has no line, or an old version or date. After adding a file, and when
`VERSION` changes, run `tools/author_stamp.py`.

Added 2026-12-29, after Sia's cluster reported the test as failed: an installed celFoam has other people's Python packages,
add-ons, perhaps OpenFOAM, and generated files beside the source, and the machine may have no git. The tool leaves those
folders alone, and the test says SKIPPED for the part that dates files by their history. In the automatic tests a missing git
stays a failure.
