#ifndef KELM_PRECISION_CONTROL_IMPL_H
#define KELM_PRECISION_CONTROL_IMPL_H

/// @file PrecisionControlImpl.h
/// Truncation of tiny C, N and P pools into the trunc sinks (ELM
/// PrecisionControlMod), kELM BGC plan B4 group (h). Bulk C only (no
/// C13/C14), no BeTR,
/// nu_com = 'RD' (the ECA block and its negative-pool aborts are skipped).

#include "biogeochem/DecompCascadeCNImpl.h"
#include "data_types/BgcColumnData.h"
#include "data_types/BgcPatchData.h"
#include "data_types/CropPatchData.h"

#include <Kokkos_Core.hpp>

namespace KELM {

namespace precision_control {
constexpr double ccrit = 1.e-8;  // ELM: PrecisionControl ccrit
constexpr double ncrit = 1.e-8;  // ELM: PrecisionControl ncrit
constexpr double pcrit = 1.e-8;  // ELM: PrecisionControl pcrit
}  // namespace precision_control

/// One C pool tested against ccrit; when it is tiny it and its N and P
/// pools all go to the sinks.
// kELM-only: the block ELM repeats per plant pool in PrecisionControl
KOKKOS_INLINE_FUNCTION
void TruncatePlantPool(int p, const Array1DReal &cpool, const Array1DReal &npool, const Array1DReal &ppool,
                       double &pc, double &pn, double &pp) {
  if (Kokkos::fabs(cpool(p)) < precision_control::ccrit) {
    pc = pc + cpool(p);
    cpool(p) = 0.0;
    pn = pn + npool(p);
    npool(p) = 0.0;
    pp = pp + ppool(p);
    ppool(p) = 0.0;
  }
}

/// One pool of a single element tested against its own threshold.
// kELM-only: the block ELM repeats for gresp, cpool, retrans and the nutrient pools
KOKKOS_INLINE_FUNCTION
void TruncatePool(int p, const Array1DReal &pool, double crit, double &sink) {
  if (Kokkos::fabs(pool(p)) < crit) {
    sink = sink + pool(p);
    pool(p) = 0.0;
  }
}

/// iscft: a prognostic crop patch; cr (used only then) its crop members.
// ELM: PrecisionControlMod :: PrecisionControl (the patch loop)
KOKKOS_INLINE_FUNCTION
void PrecisionControlPatch(int p, const BgcPatchData &pat, bool iscft, const CropPatchData &cr) {
  const VegElementState &c = pat.cs.base, &n = pat.ns.base, &q = pat.ps.base;
  double pc = 0.0, pn = 0.0, pp = 0.0;
  TruncatePlantPool(p, c.leaf, n.leaf, q.leaf, pc, pn, pp);
  TruncatePlantPool(p, c.leaf_storage, n.leaf_storage, q.leaf_storage, pc, pn, pp);
  TruncatePlantPool(p, c.leaf_xfer, n.leaf_xfer, q.leaf_xfer, pc, pn, pp);
  TruncatePlantPool(p, c.froot, n.froot, q.froot, pc, pn, pp);
  TruncatePlantPool(p, c.froot_storage, n.froot_storage, q.froot_storage, pc, pn, pp);
  TruncatePlantPool(p, c.froot_xfer, n.froot_xfer, q.froot_xfer, pc, pn, pp);
  if (iscft) {
    const CropElementState &gc = cr.cs.base, &gn = cr.ns.base, &gp = cr.ps.base;
    TruncatePlantPool(p, gc.grain, gn.grain, gp.grain, pc, pn, pp);
    TruncatePlantPool(p, gc.grain_storage, gn.grain_storage, gp.grain_storage, pc, pn, pp);
  }
  TruncatePlantPool(p, c.livestem, n.livestem, q.livestem, pc, pn, pp);
  TruncatePlantPool(p, c.livestem_storage, n.livestem_storage, q.livestem_storage, pc, pn, pp);
  TruncatePlantPool(p, c.livestem_xfer, n.livestem_xfer, q.livestem_xfer, pc, pn, pp);
  TruncatePlantPool(p, c.deadstem, n.deadstem, q.deadstem, pc, pn, pp);
  TruncatePlantPool(p, c.deadstem_storage, n.deadstem_storage, q.deadstem_storage, pc, pn, pp);
  TruncatePlantPool(p, c.deadstem_xfer, n.deadstem_xfer, q.deadstem_xfer, pc, pn, pp);
  TruncatePlantPool(p, c.livecroot, n.livecroot, q.livecroot, pc, pn, pp);
  TruncatePlantPool(p, c.livecroot_storage, n.livecroot_storage, q.livecroot_storage, pc, pn, pp);
  TruncatePlantPool(p, c.livecroot_xfer, n.livecroot_xfer, q.livecroot_xfer, pc, pn, pp);
  TruncatePlantPool(p, c.deadcroot, n.deadcroot, q.deadcroot, pc, pn, pp);
  TruncatePlantPool(p, c.deadcroot_storage, n.deadcroot_storage, q.deadcroot_storage, pc, pn, pp);
  TruncatePlantPool(p, c.deadcroot_xfer, n.deadcroot_xfer, q.deadcroot_xfer, pc, pn, pp);
  TruncatePool(p, pat.cs.gresp_storage, precision_control::ccrit, pc);
  TruncatePool(p, pat.cs.gresp_xfer, precision_control::ccrit, pc);
  TruncatePool(p, c.pool, precision_control::ccrit, pc);
  if (iscft) TruncatePool(p, pat.cs.xsmrpool, precision_control::ccrit, pc);
  TruncatePool(p, pat.ns.nutrient.retrans, precision_control::ncrit, pn);
  TruncatePool(p, pat.ps.nutrient.retrans, precision_control::pcrit, pp);
  TruncatePool(p, n.pool, precision_control::ncrit, pn);
  TruncatePool(p, q.pool, precision_control::pcrit, pp);
  c.trunc(p) = c.trunc(p) + pc;
  n.trunc(p) = n.trunc(p) + pn;
  q.trunc(p) = q.trunc(p) + pp;
}

/// Every level of the column (nlevdecomp_full), as in ELM.
// ELM: PrecisionControlMod :: PrecisionControl (the column loops)
KOKKOS_INLINE_FUNCTION
void PrecisionControlColumn(int c, int nlevdecomp_full, int npools, const BgcColumnData &col) {
  const ColElementState &cs = col.cs.base, &ns = col.ns.base;
  for (int j = 0; j < nlevdecomp_full; ++j) {
    double cc = 0.0, cn = 0.0;
    for (int k = 0; k < npools; ++k) {
      if (Kokkos::fabs(cs.decomp_pools_vr(c, j, k)) < precision_control::ccrit) {
        cc = cc + cs.decomp_pools_vr(c, j, k);
        cs.decomp_pools_vr(c, j, k) = 0.0;
        cn = cn + ns.decomp_pools_vr(c, j, k);
        ns.decomp_pools_vr(c, j, k) = 0.0;
      }
    }
    cs.trunc_vr(c, j) = cs.trunc_vr(c, j) + cc;
    ns.trunc_vr(c, j) = ns.trunc_vr(c, j) + cn;
  }
  // ELM writes a log line for each reset.
  const double crit = precision_control::ncrit / 1e4;
  for (int j = 0; j < nlevdecomp_full; ++j) {
    if (Kokkos::fabs(col.ns.smin_no3_vr(c, j)) < crit && col.ns.smin_no3_vr(c, j) < 0.0) col.ns.smin_no3_vr(c, j) = 0.0;
    if (Kokkos::fabs(col.ns.smin_nh4_vr(c, j)) < crit && col.ns.smin_nh4_vr(c, j) < 0.0) col.ns.smin_nh4_vr(c, j) = 0.0;
  }
}

}  // namespace KELM

#endif
