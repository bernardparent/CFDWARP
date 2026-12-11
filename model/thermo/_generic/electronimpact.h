#ifndef ELECTRONIMPACT_H

#define ELECTRONIMPACT_H
#include <src/common.h>

double _EoverN_from_Te_chieminus_N2v1(double Te, double chieminus);

double _EoverN_from_Te_chieminus_N2v2(double Te, double chieminus);

double _EoverN_from_Te_chieminus_N2v3(double Te, double chieminus);
  
double _EoverNk_from_Te(long spec, double Te);

double _EoverNk_from_Te_chieminus(long spec, double Te, double chieminus);

double _Tek_from_EoverN(long spec, double EoverN);

double _zetavk_from_Te(long spec, double Te);

double _Lek_from_Te(long spec, double Te);

#endif
