<!--
  This file is part of MADNESS.

  SPDX-FileCopyrightText: The MADNESS developers
  SPDX-License-Identifier: MIT
-->

# Relicensing to MIT: open issues

MADNESS has moved from GPL-2.0-or-later to the MIT License. Every MADNESS
file now carries an SPDX header or is covered by `REUSE.toml`, and CI runs
`reuse lint` (`.github/workflows/reuse.yml`). The items below are still open.
Remove each one from this file when it is resolved, and remove any file it
names from `.github/reuse-pending.txt`, so CI checks it again.

## Files without a license label

The REUSE check in CI allows only these files to lack license information.
They are listed in `.github/reuse-pending.txt`.

1. **Slymer files (CC-BY-NC-4.0).** Eight files in `src/madness/chem` say:
   "This file is a part of Slymer, which is distributed under the Creative
   Commons Attribution-NonCommercial 4.0 International Public License.
   (c) 2017 Stony Brook University."
   - `ESInterface.h`, `NWChem.cc`, `NWChem.h`, `basis.h`, `gaussian.cc`,
     `gaussian.h`, `polynomial.cc`, `polynomial.h`
   - A non-commercial license conflicts with distributing MADNESS under MIT.
   - Options:
     - Stony Brook University relicenses these files under MIT.
     - Keep them under CC-BY-NC-4.0 and record that in `REUSE.toml`. MADNESS
       could then not be used commercially while they are part of it.
     - Remove or rewrite them.

2. **AIP LaTeX styles.** `doc/Latex/apps/nemo_mp2/aip.sty` and `aip.bst` are
   1989 American Institute of Physics journal styles by Charles Karney. They
   are used by the nemo_mp2 manual.
   - `aip.sty` states no license.
   - `aip.bst` allows copying only if the file is unchanged or renamed.
   - Options: delete them, and build the manual with a current class such as
     REVTeX; or record their terms with a `LicenseRef-` entry in `REUSE.toml`.

## Labels to confirm

3. **Basis-set files** are labeled as MADNESS data in `REUSE.toml`. They most
   likely come from published basis-set libraries, so they may need different
   attribution:
   - `src/madness/chem/{3-21g,6-31g,6-31gss,aug-cc-pvdz,def2-SVP,sto-3g,sto-6g}`
   - `src/apps/periodic_old/sto-3g`
   - `src/apps/pno/auxbas`

4. **TiledArray-derived CMake modules.**
   `cmake/modules/Convert{Includes,Libraries}ListToCompilerArgs.cmake` came
   from TiledArray, which is GPLv3. Relabeling them MIT relies on Virginia
   Tech's agreement. They still say "This file is a part of TiledArray".

5. **Third-party labels in `REUSE.toml`.** The copyright holders and licenses
   for Elemental, pmrrr, muParser, TinyXML, Catch, `FindFFTW.cmake`,
   `FindTBB.cmake`, `AddCustomTargetSubproject.cmake` and `lookup3.c` come from
   the notices in those files and their upstream projects. They are worth a
   second look.

## Agreements and attribution

6. **Institutional sign-off.** Confirm that every institution that held
   copyright in a GPL header agreed to the relicensing: Oak Ridge National
   Laboratory (UT-Battelle, for DOE), Virginia Tech, and Stony Brook
   University. Agreements from individual contributors do not cover work
   owned by their employers.

7. **Unidentified contributors.** These git authors from the GPL era are not
   yet in `CONTRIBUTORS.md`, because their real names are unknown. Each needs
   a name and a signed agreement, or confirmation that their code is gone.
   - `hqi` (2006–07, octtree/loadbal)
   - `sugikis` (2006–07; possibly Shinichiro Sugiki)
   - `jakiej` (2008–11; possibly Jun Jia)
   - `krsticps` (2008–09, tdse; possibly Predrag Krstić)
   - `iitaka1142` (2008–10, `apps/ii`; possibly Toshiaki Iitaka)
   - `pmsutter` (2009, Navier-Stokes and muParser; possibly Paul M. Sutter)
   - `cobodo` (2010–11, model core potentials)
   - `ss5928ss2000` (2007–10)
   - `tanutarou` (2016, AVX `mtxmq`)
   - `tscharfe` (2025, `constants.h`)
   - `vz <you@example.com>` (2021, `stubmpi.h`)

8. **Contributors before 2006.** The git history starts in January 2006.
   Anyone whose code predates it needs to be added to `CONTRIBUTORS.md` by
   hand, if they signed.

## Policy decisions

9. **Copyright line in `LICENSE`.** It currently reads "The MADNESS developers
   and contributing institutions". Decide whether to name the main
   institutions instead.

10. **DCO sign-off.** `CONTRIBUTING.md` requires `Signed-off-by:` lines.
    Decide whether to enforce this in CI, or make it a recommendation.
