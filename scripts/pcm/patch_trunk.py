"""Patch the Generic PCM trunk (r4609) for the 3-D K_layer runs.  Idempotent.

    python patch_trunk.py /scratch/$USER/pcm/trunk

1. The turbulent diffusivity zkh (vdif_kc) is computed but never written.  The
   flux-gradient K_eff of diagnostics3d sees only the resolved flow, so the sub-grid
   part of the leak through the stable layer needs zkh in diagfi ("zkh", on
   interfaces: level k is the bottom interface of layer k).  UseTurbDiff (default
   .true.) routes vertical diffusion through turbdiff_mod.F90, not vdifc_mod.F, so
   both get the output; the first B0 run, with only vdifc patched, wrote no zkh.
2. generic_cloud_common_h.F90 opens table_tracers_condensable on the fixed unit 117
   from every OpenMP thread, and two threads race on it ("End of file" on some
   ranks), which forced OMP_NUM_THREADS=1.  The read goes in a named critical section.

Record the result with ``svn diff`` (the tree was clean at r4609 before this).
"""
import sys
from pathlib import Path

phy = Path(sys.argv[1]) / "LMDZ.GENERIC/libf/phygeneric"


def patch(path: Path, old: str, new: str, tag: str) -> None:
    text = path.read_text()
    if tag in text:
        print(f"{path.name}: already patched")
        return
    if text.count(old) != 1:
        raise SystemExit(f"{path.name}: anchor found {text.count(old)} times, expected 1")
    path.write_text(text.replace(old, new))
    print(f"{path.name}: patched")


# 1. zkh output (fixed-form Fortran: statements from column 7, continuation in column 6)
patch(phy / "vdifc_mod.F",
      "      use tracer_h, only: igcm_h2o_vap, igcm_h2o_ice\n",
      "      use tracer_h, only: igcm_h2o_vap, igcm_h2o_ice\n"
      "      use write_output_mod, only: write_output ! meromixis: zkh\n",
      "meromixis: zkh")
patch(phy / "vdifc_mod.F",
      "               zkv(ig,ilev) = max(kmixmin,zkv(ig,ilev))\n"
      "            end do\n"
      "         end do\n"
      "      end if\n",
      "               zkv(ig,ilev) = max(kmixmin,zkv(ig,ilev))\n"
      "            end do\n"
      "         end do\n"
      "      end if\n"
      "!     meromixis: sub-grid diffusivity for the K_layer runs\n"
      "      call write_output('zkh','eddy diffusivity (heat, tracers)',\n"
      "     &     'm2.s-1',zkh(:,1:nlay))\n",
      "meromixis: sub-grid diffusivity")

patch(phy / "turbdiff_mod.F90",
      "!JL12 change zkv at the surface by zcdv to calculate the surface momentum flux properly\n",
      "!     meromixis: sub-grid diffusivity for the K_layer runs (before zkh(:,1) becomes zcdh)\n"
      "      call write_output('zkh','eddy diffusivity (heat, tracers)','m2.s-1',zkh(:,1:nlay))\n\n"
      "!JL12 change zkv at the surface by zcdv to calculate the surface momentum flux properly\n",
      "meromixis: sub-grid diffusivity for the K_layer runs (before")

# 2. serialise the table read
cc = phy / "generic_cloud_common_h.F90"
patch(cc,
      "        open(117,file=trim(datadir)//'/table_tracers_condensable',form='formatted',status='old')\n",
      "!$OMP CRITICAL (meromixis_table117)\n"
      "        open(117,file=trim(datadir)//'/table_tracers_condensable',form='formatted',status='old')\n",
      "meromixis_table117")
patch(cc,
      "        close(117)\n",
      "        close(117)\n"
      "!$OMP END CRITICAL (meromixis_table117)\n",
      "END CRITICAL (meromixis_table117)")
