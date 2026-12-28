# A stand-in add-on for the tests

The smallest complete add-on (decision 0171): a library that supplies the strain at which the
strength curve is read (decision 0164), here simply twice the cell's own plastic strain, with its
check and one case. Copy it to start an add-on of your own. `tests/test_strength_variable.sh`
builds and runs it, `tests/test_offline_install.sh` packs and installs it.
