#pragma once
// Symmetry operators from a Hall space-group symbol (S. R. Hall, Acta Cryst. A37 (1981) 517; International Tables B, 1.4):
// older COD entries give only the symbol.
#include "core/phase.h"

namespace xrd {

// every operator of the group with lattice centring; empty when the symbol is not understood
QVector<SymOp> hallOperators(const QString &symbol);
bool sameGroup(const QVector<SymOp> &a, const QVector<SymOp> &b);   // the same set, translations modulo the cell

}  // namespace xrd
