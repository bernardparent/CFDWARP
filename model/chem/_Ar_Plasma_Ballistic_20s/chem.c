// SPDX-License-Identifier: BSD-2-Clause
/*
Copyright 2026 Bernard Parent

Redistribution and use in source and binary forms, with or without modification, are
permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this list of
   conditions and the following disclaimer.

2. Redistributions in binary form must reproduce the above copyright notice, this list
   of conditions and the following disclaimer in the documentation and/or other
   materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND ANY
EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF 
MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL
THE COPYRIGHT HOLDER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, 
SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT
OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS 
INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT
LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
*/

/*
Ballistic electron model (birth-potential multigroup model) in argon:
B. Parent and B. Perry, "Birth-Potential Multigroup Fluid Model for Ballistic Electrons:
Breakdown and Cathode Sheath Regimes", arXiv:2610.02139, 2026, revised version v48a [parent2026].
The ionization by an external electron beam (Reaction 10) follows B. Parent, M. N. Shneider and
S. O. Macheret, "Sheath governing equations in computational weakly-ionized plasmadynamics",
J. Comput. Phys. 232:234-251, 2013 [parent2013]; it is not part of Table 1 of parent2026.

Species 0 is the bulk electron group; species 1..nb-1 are the volumetric ballistic groups
ordered by energy (1 is the least energetic) and species nb is the group of the electrons
emitted from the cathode. The equation numbers below refer to parent2026.

The reactions of Table 1 are not in standard form: their products carry fractional weights
(f_j, g_j, chi_bk, Y) that depend on the potential, on the electric field, on N_Ar and on the energy
of the electron. The source terms and their Jacobian are hence hard-coded here rather than built on
chem_share.c. Each reaction is written as a rate of progress omega (1/(m3 s)) with its derivatives,
and each of its products as a weight nu per event; find_W_Q_parent2026() adds to W the mass of the
products and to Q the energy they carry. Every contribution to the Jacobian of W goes through
add_to_dW_term(), which, as in chem_share.c, keeps only the negative contributions unless TEST is
defined; the one exception is the gain of the bulk in Reaction 6. A species that is not changed by
a reaction (Ar in Reactions 3, 4 and 7, e0 in Reaction 9 and e_b in Reaction 8) is left out of both
sides; the bulk electron of Reaction 1 is written on both sides.
*/

#include <model/chem/_chem.h>
#include <model/_model.h>
#include <model/thermo/_thermo.h>
#include <model/transport/_transport.h>
#include <model/share/chem_share.h>
#include <model/share/model_share.h>
#include <model/emfield/_emfield.h>
#include <model/fluid/_fluid.h>
#include <model/share/fluid_plasma_share.h>
#include <src/control.h>
#include <exm.h>
#include "hayashi.h"
#include "chem.h"

#ifndef _FLUID_PLASMA
#error The Ar_Plasma_Ballistic_20s chemical solver can not be compiled with a fluid module without plasma support.
#endif

/* tables in the electron energy, from XTAB_EPSMIN to XTAB_EPSMAX eV, uniform in ln(eps); they depend
   only on the cross-sections and on epsOPB, and are built once the control file is read */
#define NXTAB 2000
#define XTAB_EPSMIN 0.05
#define XTAB_EPSMAX 2.0e4
static double xtab_lnmin,xtab_dln;
static double xtab_EcritN[NXTAB];  /* Ecrit(eps)/N_Ar in V m2, Eqs. (11) and (12) */
static double xtab_back[NXTAB];    /* sigma_back/sigma_mom, Eqs. (15) and (88) */


void write_model_chem_template(FILE **controlfile){
  wfprintf(*controlfile,
    "  %s(\n"
    "    BALLISTIC=TRUE;     {FALSE: no ballistic electrons; the model then collapses to the fluid LEA model}\n"
    "    phigauge=1000.0;    {V, potential mapped to the zero of the energy axis (Eq. 3)}\n"
    "    phicathode=0.0;     {V, potential of the cathode}\n"
    "    epsemit=1.0;        {eV, energy of the electrons emitted from the cathode}\n"
    "    Tborn=1600.0;       {K, temperature at which electrons are created in the volume}\n"
    "    a=1.09;             {constant a of the runaway fraction (Eq. 13)}\n"
    "    q=2.12;             {constant q of the runaway fraction (Eq. 13)}\n"
    "    epsOPB=10.0;        {eV, shape parameter of the energy distribution of the secondaries (Eq. 28)}\n"
    "    epspair=25.35;      {eV, energy spent per ionization after de-beaming (Eq. 41)}\n"
    "    epssub=4.455;       {eV, energy of the electrons created by the ionization after de-beaming (Reaction 8)}\n"
    "    kfactReaction7=0.0; {factor multiplying the rate coefficient of Reaction 7 (Eq. 59); 0 turns it off}\n"
    "    kturnmax=1e12;      {1/s, cap on the turning point rate coefficient (Eq. 55)}\n"
    "    Qbeamext=0.0;       {W/m3, power deposited by an external electron beam (Reaction 10)}\n"
    "    {lines followed by the ballistic electrons, needed at all the fluid nodes: either straight lines that start from the\n"
    "     cathode and spread at its edges, or a constant direction; where the zones of several calls overlap, the last prevails}\n"
    "    FindBallisticElectronLinesFromCathode(is,"if2DL("js,")if3DL("ks,")" ie,"if2DL("je,")if3DL("ke,")" {zone where the lines are set}\n"
    "                                          is,"if2DL("js,")if3DL("ks,")" is,"if2DL("je,")if3DL("ke,")" {cathode}\n"
    "                                          1e-3); {m, thickness of the cathode sheath}\n"
    "    {\n"
    "    SetBallisticElectronLines(is,"if2DL("js,")if3DL("ks,")" ie,"if2DL("je,")if3DL("ke,")" 1.0"if2DL(",0.0")if3DL(",0.0")");\n"
    "    }\n"
    "    {levels in eV in increasing order, here uniform between 0 and phigauge-phicathode; the lowest one must not\n"
    "     lie below the cathode; they are kept when Model() is called again in Cycle() without them}\n"
    "    for (cnt,1,%d, epslevel[cnt]=(cnt-1)/%d*(phigauge-phicathode););\n"
    "  );\n"
  ,_CHEM_ACTIONNAME,nb,nb-1);
}


/* energy in eV lost by an electron of energy eps (eV) in the inelastic channel ch: the threshold, and, for the
   ionization, the threshold plus the mean energy of the secondary, Eq. (28) (Section 2.3) */
static double _Deltaeps(gl_t *gl, long ch, double eps){
  double Deltaeps,X;
  Deltaeps=_Deltaeps_inel_Hayashi(ch);
  if (ch==HAYASHI_INEL_IZ){
    X=0.5*(eps-Deltaeps)/gl->model.chem.epsOPB;
    if (X>1e-8) Deltaeps+=gl->model.chem.epsOPB*log(1.0+X*X)/(2.0*atan(X));
  }
  return(Deltaeps);
}


/* mean energy in eV of the secondary of an ionization by an electron of energy eps (eV), Eq. (28) */
static double _epssec(gl_t *gl, double eps){
  return(_Deltaeps(gl,HAYASHI_INEL_IZ,eps)-_Deltaeps_inel_Hayashi(HAYASHI_INEL_IZ));
}


/* number of ionizations made by an isotropic electron of energy eps (eV) as it slows down, Eq. (41) */
static double _Y(gl_t *gl, double eps){
  return(max(0.0,eps-_Deltaeps_inel_Hayashi(HAYASHI_INEL_IZ))/gl->model.chem.epspair);
}


/* Y averaged over the energy of the secondary of an ionization by an electron of energy eps (eV), Eq. (45);
   zero below 3 eps_iz */
static double _Ybar(gl_t *gl, double eps){
  double X,Xiz,epsiz,epsOPB;
  epsiz=_Deltaeps_inel_Hayashi(HAYASHI_INEL_IZ);
  epsOPB=gl->model.chem.epsOPB;
  X=0.5*(eps-epsiz)/epsOPB;
  Xiz=epsiz/epsOPB;
  if (X<=Xiz) return(0.0);
  return(epsOPB*log((1.0+X*X)/(1.0+Xiz*Xiz))/(2.0*gl->model.chem.epspair*atan(X))
        -epsiz/gl->model.chem.epspair*(1.0-atan(Xiz)/atan(X)));
}


/* end energy in eV of an electron of energy eps (eV), Eq. (32): the lowest inelastic threshold is the
   one of channel 0 */
static double _epsend(gl_t *gl, double eps){
  if (eps<_Deltaeps_inel_Hayashi(0)) return(eps);
  return(gl->model.chem.epssub);
}


/* value of the table xtab at the energy eps in eV, interpolated linearly in ln(eps) and held constant
   outside of the table */
static double _xtab(double *xtab, double eps){
  double t,f;
  long n;
  if (eps<=XTAB_EPSMIN) return(xtab[0]);
  t=(log(eps)-xtab_lnmin)/xtab_dln;
  if (t>=(double)(NXTAB-1)) return(xtab[NXTAB-1]);
  n=(long)t;
  f=t-(double)n;
  return(xtab[n]+f*(xtab[n+1]-xtab[n]));
}


/* tables of Ecrit(eps)/N_Ar (Eqs. (11) and (12), with the loss of Eq. (28) for the ionization) and of
   sigma_back/sigma_mom (Eqs. (15) and (88)) */
static void build_tables(gl_t *gl){
  long n,ch,it;
  double eps,loss,ratio,lo,hi,zeta,g;
  xtab_lnmin=log(XTAB_EPSMIN);
  xtab_dln=(log(XTAB_EPSMAX)-xtab_lnmin)/(double)(NXTAB-1);
  for (n=0; n<NXTAB; n++){
    eps=exp(xtab_lnmin+(double)n*xtab_dln);
    /* the friction F/N_Ar of Eq. (11) */
    loss=0.0;
    for (ch=0; ch<HAYASHI_NUMINEL; ch++) loss+=_sigma_inel_Hayashi(ch,eps)*_Deltaeps(gl,ch,eps);
    xtab_EcritN[n]=loss;
    /* the screening parameter zeta of Eq. (15), by bisection, sigma_mom/sigma_tot decreasing from 1 at zeta=0 */
    ratio=_sigma_el_Hayashi(eps)/_sigma_tot_Hayashi(eps);
    zeta=0.0;
    if (ratio<1.0){
      lo=0.0;
      hi=1.0-1e-12;
      for (it=0; it<100; it++){
        zeta=0.5*(lo+hi);
        g=(1.0-zeta)/(2.0*zeta*zeta)*((1.0+zeta)*log((1.0+zeta)/(1.0-zeta))-2.0*zeta);
        if (g>ratio) lo=zeta; else hi=zeta;
      }
      zeta=0.5*(lo+hi);
    }
    if (zeta<1e-3) xtab_back[n]=0.5;
      else xtab_back[n]=zeta*zeta/((1.0+zeta)*log((1.0+zeta)/(1.0-zeta))-2.0*zeta);
  }
  /* Ecrit(eps) is the maximum of the friction at the energies above eps, Eq. (12) */
  for (n=NXTAB-2; n>=0; n--) xtab_EcritN[n]=max(xtab_EcritN[n],xtab_EcritN[n+1]);
}


static void find_group_geometry(gl_t *gl){
  long j,jj;
  gl_model_chem_t *chem;

  chem=&(gl->model.chem);
  /* windows of the volumetric groups, Eqs. (3)-(5) */
  for (j=1; j<nb; j++){
    chem->philo[j]=chem->phigauge-chem->epslevel[j+1];
    chem->phihi[j]=chem->phigauge-chem->epslevel[j];
    chem->phimid[j]=0.5*(chem->philo[j]+chem->phihi[j]);
    chem->Deltaphi[j]=chem->phihi[j]-chem->philo[j];
  }
  /* r_j is the width of the adjacent less energetic window over the one of group j (App. D);
     group 1 has no such window and r[1] is not used */
  chem->r[1]=1.0;
  for (j=2; j<nb; j++) chem->r[j]=chem->Deltaphi[j-1]/chem->Deltaphi[j];
  /* emission group, Eq. (6) */
  chem->phiemit=chem->phicathode-chem->epsemit;
  chem->philo[nb]=chem->phiemit;
  chem->phihi[nb]=chem->phiemit;
  chem->phimid[nb]=chem->phiemit;
  chem->Deltaphi[nb]=0.0;
  chem->r[nb]=0.0;
  chem->epsborn=1.5*kB*chem->Tborn/echarge;
  /* destination b' of the Coulomb drag (Section 2.6): the most energetic volumetric group whose window lies
     entirely above the one of group b, that is b-1 for a volumetric group; for the emission group, whose
     potential may lie inside a window when the levels don't follow the cathode, the most energetic group
     whose mean potential far from its window (at phigauge) is above phiemit; 0 (the bulk) if there is none */
  for (j=1; j<=nb; j++){
    chem->coul_dest[j]=0;
    for (jj=j-1; jj>=1; jj--){
      if ((j<nb && chem->philo[jj]>=chem->phihi[j]) || (j==nb && _phibar(gl,jj,chem->phigauge)>chem->phiemit)) {
        chem->coul_dest[j]=jj;
        break;
      }
    }
  }
}


void read_model_chem_actions_2(char *actionname, char **argum, SOAP_codex_t *codex){
  zone_t zone,cathode;
  long i,j,k,dim;
  double norm,d;
  dim_t n;
  np_t *np=*((readcontrolarg_t *)codex->action_args)->np;
  gl_t *gl=((readcontrolarg_t *)codex->action_args)->gl;

  if (strcmp(actionname,"SetBallisticElectronLines")==0) {
    SOAP_substitute_all_argums(argum, codex);
    if (SOAP_number_argums(*argum)!=nd*3)
      SOAP_fatal_error(codex,"Number of arguments not equal to %d in SetBallisticElectronLines(); action.",nd*3);
    find_zone_from_argum(*argum, 0, gl, codex, &zone);
    norm=0.0;
    for (dim=0; dim<nd; dim++){
      n[dim]=SOAP_get_argum_double(codex,*argum,2*nd+dim);
      norm+=sqr(n[dim]);
    }
    if (norm==0.0) SOAP_fatal_error(codex,"The components of the vector given to SetBallisticElectronLines() can not all be zero.");
    find_zone_intersection(zone,gl->domain_lim,&zone);
    for_ijk(zone,is,js,ks,ie,je,ke){
      for (dim=0; dim<nd; dim++) np[_ai(gl,i,j,k)].bs->ballisticline[dim]=n[dim]/sqrt(norm);
    }
    codex->ACTIONPROCESSED=TRUE;
  }

  if (strcmp(actionname,"FindBallisticElectronLinesFromCathode")==0) {
    SOAP_substitute_all_argums(argum, codex);
    if (SOAP_number_argums(*argum)!=nd*4+1)
      SOAP_fatal_error(codex,"Number of arguments not equal to %d in FindBallisticElectronLinesFromCathode(); action.",nd*4+1);
    find_zone_from_argum(*argum, 0, gl, codex, &zone);
    find_zone_from_argum(*argum, 2*nd, gl, codex, &cathode);
    d=SOAP_get_argum_double(codex,*argum,4*nd);
    if (d<=0.0) SOAP_fatal_error(codex,"The sheath thickness given to FindBallisticElectronLinesFromCathode() must be positive.");
    find_ballisticlines_from_cathode(np, gl, zone, cathode, d);
    codex->ACTIONPROCESSED=TRUE;
  }
}


void read_model_chem_actions(char *actionname, char **argum, SOAP_codex_t *codex){
  long numvarsinit,i,j,k,l,dim;
  double norm;
  char varname[100];
  void (*action_original) (char *, char **, struct SOAP_codex_t *);
  np_t *np=*((readcontrolarg_t *)codex->action_args)->np;
  gl_t *gl=((readcontrolarg_t *)codex->action_args)->gl;
  gl_model_chem_t *chem;

  chem=&(gl->model.chem);
  if (strcmp(actionname,_CHEM_ACTIONNAME)==0) {
    SOAP_count_all_vars(codex, &numvarsinit);

    if (((readcontrolarg_t *)codex->action_args)->VERBOSE) wfprintf(stdout,"%s..",_CHEM_ACTIONNAME);
    gl->MODEL_CHEM_READ=TRUE;

    action_original=codex->action;
    codex->action=&read_model_chem_actions_2;
    SOAP_process_code(*argum, codex, SOAP_VARS_KEEP_ALL);
    codex->action=action_original;

    find_bool_var_from_codex(codex,"BALLISTIC",&chem->BALLISTIC);
    find_double_var_from_codex(codex,"phigauge",&chem->phigauge);
    find_double_var_from_codex(codex,"phicathode",&chem->phicathode);
    if (chem->phigauge<=chem->phicathode) SOAP_fatal_error(codex,"phigauge must be greater than phicathode.");
    find_double_var_from_codex(codex,"epsemit",&chem->epsemit);
    if (chem->epsemit<=0.0) SOAP_fatal_error(codex,"epsemit must be positive: the density of the emission group at the cathode is its flux divided by its speed.");
    find_double_var_from_codex(codex,"Tborn",&chem->Tborn);
    if (chem->Tborn<0.0) SOAP_fatal_error(codex,"Tborn must not be negative.");
    find_double_var_from_codex(codex,"a",&chem->a);
    if (chem->a<=0.0) SOAP_fatal_error(codex,"a must be positive.");
    find_double_var_from_codex(codex,"q",&chem->q);
    if (chem->q<=1.0) SOAP_fatal_error(codex,"q must be greater than 1.");
    find_double_var_from_codex(codex,"epsOPB",&chem->epsOPB);
    if (chem->epsOPB<=0.0) SOAP_fatal_error(codex,"epsOPB must be positive.");
    find_double_var_from_codex(codex,"epspair",&chem->epspair);
    if (chem->epspair<=0.0) SOAP_fatal_error(codex,"epspair must be positive.");
    find_double_var_from_codex(codex,"epssub",&chem->epssub);
    if (chem->epssub<0.0) SOAP_fatal_error(codex,"epssub must not be negative.");
    find_double_var_from_codex(codex,"kfactReaction7",&chem->kfactReaction7);
    if (chem->kfactReaction7<0.0) SOAP_fatal_error(codex,"kfactReaction7 must not be negative.");
    find_double_var_from_codex(codex,"kturnmax",&chem->kturnmax);
    if (chem->kturnmax<=0.0) SOAP_fatal_error(codex,"kturnmax must be positive.");
    find_double_var_from_codex(codex,"Qbeamext",&chem->Qbeamext);
    if (chem->Qbeamext<0.0) SOAP_fatal_error(codex,"Qbeamext must not be negative.");
    if (chem->BALLISTIC) for_ijk(gl->domain,is,js,ks,ie,je,ke){
      l=_ai(gl,i,j,k);
      norm=0.0;
      for (dim=0; dim<nd; dim++) norm+=sqr(np[l].bs->ballisticline[dim]);
      if (norm==0.0 && is_node_valid(np[l],TYPELEVEL_FLUID))
        SOAP_fatal_error(codex,"The line of the ballistic electrons isn't set at the node i=%ld j=%ld k=%ld. Within %s(), call FindBallisticElectronLinesFromCathode() or SetBallisticElectronLines() for all the fluid nodes.",i,j,k,_CHEM_ACTIONNAME);
    }
    chem->epslevel[0]=0.0;
    for (j=1; j<=nb; j++){
      sprintf(varname,"epslevel[%ld]",j);
      find_double_var_from_codex(codex,varname,&chem->epslevel[j]);
    }
    if (chem->epslevel[1]<0.0) SOAP_fatal_error(codex,"epslevel[1] must not be negative.");
    for (j=2; j<=nb; j++){
      if (chem->epslevel[j]<=chem->epslevel[j-1])
        SOAP_fatal_error(codex,"The levels epslevel[1]..epslevel[%d] must be in increasing order.",nb);
    }
    /* a birth below the lowest level would be given to group nb-1 with too little energy (find_g()) */
    if (chem->phicathode<chem->phigauge-chem->epslevel[nb]-1e-9*(chem->phigauge-chem->phicathode))
      SOAP_fatal_error(codex,"The cathode (phicathode=%E V) is below the lowest level (phigauge-epslevel[%d]=%E V): increase epslevel[%d].",
                       chem->phicathode,nb,chem->phigauge-chem->epslevel[nb],nb);
    find_group_geometry(gl);
    build_tables(gl);

    SOAP_clean_added_vars(codex,numvarsinit);
    codex->ACTIONPROCESSED=TRUE;
  }
}


/* destination weights g_j (j=0..nb, nonzero only for j=1..nb-1) of an electron born at phibirth,
   and their derivatives with respect to phibirth, Eqs. (17)-(19); a birth above the window of
   group 1 goes to group 1 and a birth below the window of group nb-1 goes to group nb-1 */
static void find_g(gl_t *gl, double phibirth, double *g, double *dgdphibirth){
  long j,jA;
  double s;
  for (j=0; j<=nb; j++){
    g[j]=0.0;
    dgdphibirth[j]=0.0;
  }
  if (phibirth>=gl->model.chem.phihi[1]) {
    g[1]=1.0;
  } else if (phibirth<gl->model.chem.philo[nb-1]) {
    g[nb-1]=1.0;
  } else {
    jA=1;
    while (jA<nb-1 && phibirth<gl->model.chem.philo[jA]) jA++;
    if (jA==nb-1) {
      g[nb-1]=1.0;
    } else {
      s=(gl->model.chem.phihi[jA]-phibirth)/gl->model.chem.Deltaphi[jA];
      g[jA]=1.0-s;
      g[jA+1]=s;
      dgdphibirth[jA]=1.0/gl->model.chem.Deltaphi[jA];
      dgdphibirth[jA+1]=-1.0/gl->model.chem.Deltaphi[jA];
    }
  }
}


/* runaway fraction f_run(E,eps) of an isotropic electron of energy eps (eV), Eqs. (13)-(15), and its derivative
   with respect to N_Ar; En is the component of E along the line of the groups, the field accelerating the groups where En<0;
   without ballistic electrons, no electron runs away */
void find_frun(gl_t *gl, double En, double NAr, double eps, double *frun, double *dfrundNAr){
  double Ec,x,B,dBdNAr,beta,dbetadNAr,back,y;
  *frun=0.0;
  *dfrundNAr=0.0;
  if (!gl->model.chem.BALLISTIC || NAr<=0.0) return;
  Ec=NAr*_xtab(xtab_EcritN,eps);
  if (-En<=Ec) return;
  /* bracket of Eq. (13); Ec is proportional to N_Ar, so that dx/dN_Ar=x*(-En)/((-En-Ec)*N_Ar) */
  x=gl->model.chem.a*Ec/(-En-Ec);
  B=1.0/(1.0+pow(x,gl->model.chem.q));
  dBdNAr=-gl->model.chem.q*pow(x,gl->model.chem.q-1.0)*sqr(B)*x*(-En)/((-En-Ec)*NAr);
  /* direction factor beta of Eq. (14), 1 for an electron at rest */
  beta=1.0;
  dbetadNAr=0.0;
  if (eps>0.0){
    back=_xtab(xtab_back,eps);
    y=2.0*NAr*_sigma_el_Hayashi(eps)*eps/(-En);
    beta=1.0-back*(1.0-exp(-y));
    dbetadNAr=-back*exp(-y)*y/NAr;
  }
  *frun=beta*B;
  *dfrundNAr=dbetadNAr*B+beta*dBdNAr;
}


/* partition coefficients f_j (j=0..nb) of an isotropic electron of energy eps (eV) at the potential phi,
   Eqs. (16) and (20), and their derivatives with respect to N_Ar */
static void find_f(gl_t *gl, double En, double NAr, double phi, double eps, double *f, double *dfdNAr){
  long j;
  double frun,dfrundNAr,g[nb+1],dgdphi[nb+1];
  find_frun(gl, En, NAr, eps, &frun, &dfrundNAr);
  find_g(gl, phi-eps, g, dgdphi);
  for (j=1; j<=nb; j++){
    f[j]=frun*g[j];
    dfdNAr[j]=dfrundNAr*g[j];
  }
  f[0]=1.0-frun;
  dfdNAr[0]=-dfrundNAr;
}


/* exp(f(ln Te)) with f the monotone spline through the control points (x,f), held constant
   outside of them, and its derivative with respect to Te */
static double _f_from_lnspline(long N, double *x, double *f, double Te, double *dfdTe){
  double lnTe,val,lo,hi;
  lnTe=log(Te);
  if (lnTe<=x[0] || lnTe>=x[N-1]){
    *dfdTe=0.0;
    if (lnTe<=x[0]) val=exp(f[0]); else val=exp(f[N-1]);
  } else {
    val=exp(EXM_f_from_monotonespline(N, x, f, lnTe));
    lo=max(x[0],lnTe-1e-6);
    hi=min(x[N-1],lnTe+1e-6);
    *dfdTe=val*(EXM_f_from_monotonespline(N, x, f, hi)-EXM_f_from_monotonespline(N, x, f, lo))/(hi-lo)/Te;
  }
  return(val);
}


/* electron-impact ionization rate coefficient k1 in m3/s, Table 2, and its derivative with respect to Te */
double _k1(double Te, double *dk1dTe){
  double lnTe_control[] = {
    10.42099, 10.56124, 10.59131, 10.65607, 10.70699, 10.7947,
    10.92818, 11.12563, 11.45201, 13.11916, 16.1181
  };
  double lnk1_control[] = {
    -76.65280, -62.60476, -58.59835, -48.07229, -43.27593, -39.10465,
    -36.06700, -34.02993, -32.4686, -29.9596, -29.25725
  };
  return(_f_from_lnspline(sizeof(lnTe_control)/sizeof(lnTe_control[0]), lnTe_control, lnk1_control, Te, dk1dTe));
}


/* mobility of the argon ions in m2/(V s), given by the transport module and corrected for the
   electric field with adjust_muk_for_Ek_effect(), as in the fluid module, and, if JACOBIAN is TRUE,
   its derivatives with respect to NAr, NAr+ and T; Emag in V/m */
static double _muArplus(gl_t *gl, spec_t rhok, double T, double Te, double Emag, bool JACOBIAN,
                        double *dmudNAr, double *dmudNArp, double *dmudT){
  spec_t rhokcopy,nuk,dmudrhok;
  chargedspec_t muk,kappac;
  double eta,kappan,N,mu,mufield;
  long k;
  *dmudNAr=0.0;
  *dmudNArp=0.0;
  *dmudT=0.0;
  N=rhok[specAr]/_m(specAr)+rhok[specArplus]/_m(specArplus);
  if (N<=0.0) return(0.0);
  /* find_nuk_eta_kappak_muk() may rewrite the densities it is given */
  for (k=0; k<ns; k++) rhokcopy[k]=rhok[k];
  find_nuk_eta_kappak_muk(gl, rhokcopy, T, Te, nuk, &eta, &kappan, kappac, muk);
  mu=muk[specArplus];
  mufield=mu;
  if (Emag>0.0) adjust_muk_for_Ek_effect(specArplus, Emag, N, &mufield);
  if (JACOBIAN){
    if (mufield<mu){
      /* field-limited mobility, proportional to N^(-1/2) */
      *dmudNAr=-0.5*mufield/N;
      *dmudNArp=-0.5*mufield/N;
    } else {
      /* the derivatives of the mobility of the transport module without the field correction (Ek=0) */
      find_dmuk_from_rhok_Tk_Ek(gl, rhok, T, 0.0, specArplus, dmudT, dmudrhok);
      *dmudNAr=dmudrhok[specAr]*_m(specAr);
      *dmudNArp=dmudrhok[specArplus]*_m(specArplus);
    }
  }
  return(mufield);
}


/* ion-impact ionization rate coefficient k2 in m3/s (Table 1, without the f_j factor) and, if JACOBIAN is TRUE,
   its derivatives with respect to NAr, NAr+ and T; Emag in V/m */
void find_k2(gl_t *gl, spec_t rhok, double T, double Te, double Emag, bool JACOBIAN,
                    double *k2, double *dk2dNAr, double *dk2dNArp, double *dk2dT){
  double N,x,F,dFdN,mu,dmudNAr,dmudNArp,dmudT;
  *k2=0.0;
  *dk2dNAr=0.0;
  *dk2dNArp=0.0;
  *dk2dT=0.0;
  N=rhok[specAr]/_m(specAr)+rhok[specArplus]/_m(specArplus);
  if (Emag<=0.0 || N<=0.0) return;
  x=Emag/N/1e-21; /* E/N in Townsends */
  F=8.2e-22*exp(-19900.0/x)+7.1e-21*exp(-46000.0/x);
  mu=_muArplus(gl, rhok, T, Te, Emag, JACOBIAN, &dmudNAr, &dmudNArp, &dmudT);
  *k2=mu*Emag*F;
  if (JACOBIAN){
    /* dF/dN=dF/dx*dx/dN with dx/dN=-x/N */
    dFdN=-(8.2e-22*19900.0*exp(-19900.0/x)+7.1e-21*46000.0*exp(-46000.0/x))/sqr(x)*x/N;
    *dk2dNAr=Emag*(dmudNAr*F+mu*dFdN);
    *dk2dNArp=Emag*(dmudNArp*F+mu*dFdN);
    *dk2dT=Emag*dmudT*F;
  }
}


/* rate coefficient in m3/s of Reaction 7 summed over the destination groups, kfactReaction7*f_run(E,epsbar)*
   sigma_mom(epsbar)*qbar, Eqs. (58) and (59), with epsbar=1.5*kB*Te, and its derivative with respect to N_Ar */
static double _k7(gl_t *gl, double En, double NAr, double Te, double *dk7dNAr){
  double epsbar,frun,dfrundNAr,c;
  epsbar=1.5*kB*Te/echarge;
  find_frun(gl, En, NAr, epsbar, &frun, &dfrundNAr);
  c=gl->model.chem.kfactReaction7*_sigma_el_Hayashi(epsbar)*sqrt(8.0*kB*Te/(pi*emass));
  *dk7dNAr=c*dfrundNAr;
  return(c*frun);
}


/* stopping cross-section S_ee in J m2 of an electron of energy eps (eV) in bulk electrons of density N0 (1/m3)
   and temperature Te (K), Eqs. (47)-(49) */
static double _See(double eps, double Te, double N0){
  double TeeV,w,G,lnLambda;
  if (eps<=0.0 || N0<=0.0 || Te<=0.0) return(0.0);
  TeeV=kB*Te/echarge;
  w=eps/TeeV;
  G=erf(sqrt(w))-4.0/sqrt(pi)*sqrt(w)*exp(-w);
  if (G<=0.0) return(0.0);
  lnLambda=23.0-log(sqrt(N0*1e-6)*pow(TeeV,-1.5));
  if (lnLambda<=0.0) return(0.0);
  return(sqr(sqr(echarge))*lnLambda*G/(8.0*pi*sqr(epsilon0)*eps*echarge));
}


/* adds one contribution to an element of the Jacobian; as in chem_share.c,
   only the negative contributions are kept unless TEST is defined */
static inline void add_to_dW_term(double *dW, double term){
#ifdef TEST
  *dW+=term;
#else
  *dW+=min(0.0,term);
#endif
}


/* a rate of progress omega in 1/(m3 s) and its derivatives with respect to the number density of
   at most numratecol species, to T and to Te */
#define numratecol 4
typedef struct {
  double omega,dT,dTe;
  long numcol,col[numratecol];
  double dN[numratecol];
} rate_t;


/* the sums of the products of the reactions: W (kg/(m3 s)) with dWdrhok (1/s), dWdT and dWdTe, and Q (W/m3) with
   dQdN (J/s), dQdT and dQdTe */
typedef struct {
  bool JACOBIAN;
  spec_t W,dWdT,dWdTe;
  spec2_t dWdrhok;
  double Q[numQballistic],dQdT[numQballistic],dQdTe[numQballistic];
  spec_t dQdN[numQballistic];
#ifdef TEST
  double nuomegamax;   /* largest rate added to W, used to check the conservation of mass and charge */
#endif
} sum_t;


/* sets rate to c*N[k1]*N[k2], or to c*N[k1] if k2<0 */
static void set_rate(rate_t *rate, double c, spec_t N, long k1, long k2){
  rate->dT=0.0;
  rate->dTe=0.0;
  rate->col[0]=k1;
  if (k2<0){
    rate->omega=c*N[k1];
    rate->numcol=1;
    rate->dN[0]=c;
  } else {
    rate->omega=c*N[k1]*N[k2];
    rate->numcol=2;
    rate->col[1]=k2;
    rate->dN[0]=c*N[k2];
    rate->dN[1]=c*N[k1];
  }
}


/* adds to the derivatives of rate with respect to the number density of species k */
static void add_to_rate_dN(rate_t *rate, long k, double dN){
  long cnt;
  for (cnt=0; cnt<rate->numcol; cnt++){
    if (rate->col[cnt]==k) {
      rate->dN[cnt]+=dN;
      return;
    }
  }
  if (rate->numcol>=numratecol) fatal_error("Too many columns in add_to_rate_dN().");
  rate->col[rate->numcol]=k;
  rate->dN[rate->numcol]=dN;
  rate->numcol++;
}


/* adds to W the species spec formed (nu>0) or destroyed (nu<0) nu times per event of rate; dnudNAr and dnudTe
   are the derivatives of nu with respect to N_Ar and Te */
static void add_W(sum_t *sum, long spec, double nu, double dnudNAr, double dnudTe, rate_t *rate){
  long cnt;
  if (nu==0.0 && dnudNAr==0.0 && dnudTe==0.0) return;
  sum->W[spec]+=_m(spec)*nu*rate->omega;
#ifdef TEST
  sum->nuomegamax=max(sum->nuomegamax,fabs(nu*rate->omega));
#endif
  if (sum->JACOBIAN){
    if (nu!=0.0){
      for (cnt=0; cnt<rate->numcol; cnt++)
        add_to_dW_term(&(sum->dWdrhok[spec][rate->col[cnt]]),_m(spec)*nu*rate->dN[cnt]/_m(rate->col[cnt]));
      add_to_dW_term(&(sum->dWdT[spec]),_m(spec)*nu*rate->dT);
      add_to_dW_term(&(sum->dWdTe[spec]),_m(spec)*nu*rate->dTe);
    }
    if (dnudNAr!=0.0) add_to_dW_term(&(sum->dWdrhok[spec][specAr]),_m(spec)*dnudNAr*rate->omega/_m(specAr));
    if (dnudTe!=0.0) add_to_dW_term(&(sum->dWdTe[spec]),_m(spec)*dnudTe*rate->omega);
  }
}


/* adds to Q[n] the energy e (J) per event of rate; dedNAr and dedTe are the derivatives of e with respect to
   N_Ar and Te */
static void add_Q(sum_t *sum, long n, double e, double dedNAr, double dedTe, rate_t *rate){
  long cnt;
  sum->Q[n]+=e*rate->omega;
  if (sum->JACOBIAN){
    for (cnt=0; cnt<rate->numcol; cnt++) sum->dQdN[n][rate->col[cnt]]+=e*rate->dN[cnt];
    sum->dQdN[n][specAr]+=dedNAr*rate->omega;
    sum->dQdT[n]+=e*rate->dT;
    sum->dQdTe[n]+=e*rate->dTe+dedTe*rate->omega;
  }
}


/* adds the products of an electron of energy eps (eV) liberated nu times per event of rate, partitioned with
   the coefficients f of find_f(), and the energy it brings to the bulk and to the groups */
static void add_liberated_electron(gl_t *gl, sum_t *sum, double eps, double *f, double *dfdNAr,
                                   double nu, double dnudNAr, rate_t *rate){
  long j;
  for (j=0; j<nb; j++) add_W(sum, j, nu*f[j], dnudNAr*f[j]+nu*dfdNAr[j], 0.0, rate);
  add_Q(sum, QB_BULKGAIN, nu*f[0]*eps*echarge, (dnudNAr*f[0]+nu*dfdNAr[0])*eps*echarge, 0.0, rate);
  add_Q(sum, QB_GROUPGAIN, nu*(1.0-f[0])*eps*echarge, (dnudNAr*(1.0-f[0])-nu*dfdNAr[0])*eps*echarge, 0.0, rate);
}


/* Reaction 8: Y ionizations per event of rate, whose electrons are created with epssub and partitioned with fsub;
   dYdNAr is the derivative of Y with respect to N_Ar; the energy of the electrons that join the bulk is
   the one of Eq. (46) and of the second line of Eq. (53) */
static void add_Reaction8(gl_t *gl, sum_t *sum, double *fsub, double *dfsubdNAr, double Y, double dYdNAr, rate_t *rate){
  if (!REACTION8 || (Y==0.0 && dYdNAr==0.0)) return;
  add_W(sum, specAr, -Y, -dYdNAr, 0.0, rate);
  add_W(sum, specArplus, Y, dYdNAr, 0.0, rate);
  add_liberated_electron(gl, sum, gl->model.chem.epssub, fsub, dfsubdNAr, Y, dYdNAr, rate);
}


/* source terms of the species, Eqs. (81)-(83) and of the argon ions (Table 1), and energy source terms Q
   (see chem.hh), and, if JACOBIAN is TRUE, their derivatives with respect to rhok (W) or Nk (Q), T and Te */
static void find_W_Q_parent2026(np_t np, gl_t *gl, spec_t rhok, double T, double Te, sum_t *sum){
  long k,s,j,b,bp,dim,ch,n;
  spec_t N;
  EXM_vec3D_t E;
  rate_t rate;
  double phi,Emag,En,NAr,NArp,Nheavy,epsborn,epssub,eps,V,sigma,Deltaeps,epsres,chi,frunres,dfrunresdNAr,kept;
  double fborn[nb+1],dfborndNAr[nb+1],fsub[nb+1],dfsubdNAr[nb+1],f[nb+1],dfdNAr[nb+1],fsec[nb+1],dfsecdNAr[nb+1];
  double g[nb+1],dgdphi[nb+1];
  double k1,dk1dTe,k2,dk2dNAr,dk2dNArp,dk2dT,k10,k7,dk7dNAr,dk7dTe,kturn,epssec,epsbar;
  double See,Seep,Seem,dTe,epsbp,Deltaepsc,c,dummy;

  for (k=0; k<ns; k++) {
    sum->W[k]=0.0;
    sum->dWdT[k]=0.0;
    sum->dWdTe[k]=0.0;
    for (s=0; s<ns; s++) sum->dWdrhok[k][s]=0.0;
    N[k]=rhok[k]/_m(k);
  }
  for (n=0; n<numQballistic; n++){
    sum->Q[n]=0.0;
    sum->dQdT[n]=0.0;
    sum->dQdTe[n]=0.0;
    for (k=0; k<ns; k++) sum->dQdN[n][k]=0.0;
  }
#ifdef TEST
  sum->nuomegamax=0.0;
#endif

  NAr=N[specAr];
  NArp=N[specArplus];
  Nheavy=NAr+NArp;
  phi=_phi(np,gl);
  find_E(np,gl,E);
  Emag=0.0;
  for (dim=0; dim<3; dim++) Emag+=sqr(E[dim]);
  Emag=sqrt(Emag);
  En=0.0;
  for (dim=0; dim<nd; dim++) En+=E[dim]*np.bs->ballisticline[dim];
  epsborn=gl->model.chem.epsborn;
  epssub=gl->model.chem.epssub;

  /* partition coefficients of the electrons liberated with epsborn (Reactions 1, 2 and 10) and with
     epssub (Reaction 8), Eqs. (13)-(20) */
  find_f(gl, En, NAr, phi, epsborn, fborn, dfborndNAr);
  find_f(gl, En, NAr, phi, epssub, fsub, dfsubdNAr);

  /* Reaction 1: e0 + Ar -> Ar+ + e0 + e_j, rate coefficient f_j(E,epsborn)*k1; the energy of the share
     f_run(E,epsborn) leaves the bulk, Eq. (21) */
  if (REACTION1){
    k1=_k1(Te,&dk1dTe);
    set_rate(&rate, k1, N, speceminus, specAr);
    rate.dTe=dk1dTe*N[speceminus]*NAr;
    add_W(sum, speceminus, -1.0, 0.0, 0.0, &rate);
    add_W(sum, specAr, -1.0, 0.0, 0.0, &rate);
    add_W(sum, specArplus, 1.0, 0.0, 0.0, &rate);
    add_W(sum, speceminus, 1.0, 0.0, 0.0, &rate);
    for (j=0; j<nb; j++) add_W(sum, j, fborn[j], dfborndNAr[j], 0.0, &rate);
    add_Q(sum, QB_BULKLOSS, (1.0-fborn[0])*epsborn*echarge, -dfborndNAr[0]*epsborn*echarge, 0.0, &rate);
    add_Q(sum, QB_GROUPGAIN, (1.0-fborn[0])*epsborn*echarge, -dfborndNAr[0]*epsborn*echarge, 0.0, &rate);
  }

  /* Reaction 2: Ar+ + Ar -> Ar+ + Ar+ + e_j, rate coefficient f_j(E,epsborn)*k2; the energy of the electron
     comes from outside of the electrons, Eq. (21) */
  if (REACTION2 && Nheavy>0.0){
    find_k2(gl, rhok, T, Te, Emag, sum->JACOBIAN, &k2, &dk2dNAr, &dk2dNArp, &dk2dT);
    set_rate(&rate, k2, N, specArplus, specAr);
    add_to_rate_dN(&rate, specArplus, dk2dNArp*NArp*NAr);
    add_to_rate_dN(&rate, specAr, dk2dNAr*NArp*NAr);
    rate.dT=dk2dT*NArp*NAr;
    add_W(sum, specArplus, -1.0, 0.0, 0.0, &rate);
    add_W(sum, specAr, -1.0, 0.0, 0.0, &rate);
    add_W(sum, specArplus, 2.0, 0.0, 0.0, &rate);
    add_liberated_electron(gl, sum, epsborn, fborn, dfborndNAr, 1.0, 0.0, &rate);
  }

  /* Reaction 10: Ar -> Ar+ + e_j, rate coefficient f_j(E,epsborn)*2.36e17*Qbeamext/N with N=NAr+NAr+ [parent2013] */
  if (REACTION10 && gl->model.chem.Qbeamext>0.0 && Nheavy>0.0){
    k10=2.36e17*gl->model.chem.Qbeamext/Nheavy;
    set_rate(&rate, k10, N, specAr, -1);
    /* omega=2.36e17*Qbeamext*NAr/(NAr+NAr+) */
    rate.dN[0]=k10*NArp/Nheavy;
    add_to_rate_dN(&rate, specArplus, -k10*NAr/Nheavy);
    add_W(sum, specAr, -1.0, 0.0, 0.0, &rate);
    add_W(sum, specArplus, 1.0, 0.0, 0.0, &rate);
    add_liberated_electron(gl, sum, epsborn, fborn, dfborndNAr, 1.0, 0.0, &rate);
  }

  /* Reactions 3 to 6, 8 and 9, for every ballistic group b */
  for (b=1; b<=nb; b++){
    eps=_eps_group(gl,b,phi);
    V=sqrt(2.0*eps*echarge/emass);

    if (V>0.0){
      /* Reaction 3: e_b + Ar -> e0 + Ar, rate coefficient f0(E,eps_b)*sigma_mom*V_b, Eq. (37); the share f_run(E,eps_b)
         stays in group b; the electron brings its end energy to the bulk, Eq. (39), and ionizes the gas through the first
         term of Reaction 8, Eq. (42) */
      if (REACTION3){
        find_f(gl, En, NAr, phi, eps, f, dfdNAr);
        set_rate(&rate, _sigma_el_Hayashi(eps)*V, N, b, specAr);
        add_W(sum, b, -f[0], -dfdNAr[0], 0.0, &rate);
        add_W(sum, speceminus, f[0], dfdNAr[0], 0.0, &rate);
        add_Q(sum, QB_BULKGAIN, f[0]*_epsend(gl,eps)*echarge, dfdNAr[0]*_epsend(gl,eps)*echarge, 0.0, &rate);
        add_Q(sum, QB_GROUPLOSS, f[0]*eps*echarge, dfdNAr[0]*eps*echarge, 0.0, &rate);
        add_Reaction8(gl, sum, fsub, dfsubdNAr, _Y(gl,eps)*f[0], _Y(gl,eps)*dfdNAr[0], &rate);
      }

      /* Reactions 4 and 5: e_b + Ar -> e_j + Ar*_k and e_b + Ar -> Ar+ + e_j + e_j', rate coefficient sigma_k*V_b;
         the primary loses Deltaeps_k, Eq. (28) for the ionization; the share chi_bk stays a beam and goes to
         g_j(phibirth_bk), Eqs. (24) and (30); the share 1-chi_bk is partitioned with f_j(E,epsres), Eq. (38),
         whose ballistic part goes to the same groups since phi-epsres=phibirth_bk; the secondary of Reaction 5
         is partitioned with f_j(E,epssec), Eq. (31); the electrons that join the bulk bring their end energy,
         Eqs. (33) and (39), and ionize the gas through the second and third terms of Reaction 8, Eqs. (43)
         and (44) */
      for (ch=0; ch<HAYASHI_NUMINEL; ch++){
        if (ch==HAYASHI_INEL_IZ && !REACTION5) continue;
        if (ch!=HAYASHI_INEL_IZ && !REACTION4) continue;
        sigma=_sigma_inel_Hayashi(ch,eps);
        if (sigma<=0.0) continue;
        Deltaeps=_Deltaeps(gl,ch,eps);
        epsres=max(0.0,eps-Deltaeps);
        chi=sqrt(max(0.0,1.0-Deltaeps/eps));
        find_frun(gl, En, NAr, epsres, &frunres, &dfrunresdNAr);
        find_g(gl, phi-epsres, g, dgdphi);
        kept=chi+(1.0-chi)*frunres;
        set_rate(&rate, sigma*V, N, b, specAr);
        add_W(sum, b, -1.0, 0.0, 0.0, &rate);
        for (j=1; j<nb; j++) add_W(sum, j, kept*g[j], (1.0-chi)*dfrunresdNAr*g[j], 0.0, &rate);
        add_W(sum, speceminus, (1.0-chi)*(1.0-frunres), -(1.0-chi)*dfrunresdNAr, 0.0, &rate);
        add_Q(sum, QB_BULKGAIN, (1.0-chi)*(1.0-frunres)*_epsend(gl,epsres)*echarge,
              -(1.0-chi)*dfrunresdNAr*_epsend(gl,epsres)*echarge, 0.0, &rate);
        add_Reaction8(gl, sum, fsub, dfsubdNAr, _Y(gl,epsres)*(1.0-chi)*(1.0-frunres),
                      -_Y(gl,epsres)*(1.0-chi)*dfrunresdNAr, &rate);
        /* the energy the groups lose: eps_b less what the primary keeps in the groups */
        Deltaepsc=(eps-kept*epsres)*echarge;
        c=-(1.0-chi)*dfrunresdNAr*epsres*echarge;
        if (ch==HAYASHI_INEL_IZ){
          add_W(sum, specAr, -1.0, 0.0, 0.0, &rate);
          add_W(sum, specArplus, 1.0, 0.0, 0.0, &rate);
          epssec=_epssec(gl,eps);
          find_f(gl, En, NAr, phi, epssec, fsec, dfsecdNAr);
          for (j=0; j<nb; j++) add_W(sum, j, fsec[j], dfsecdNAr[j], 0.0, &rate);
          add_Q(sum, QB_BULKGAIN, fsec[0]*min(epssec,epssub)*echarge, dfsecdNAr[0]*min(epssec,epssub)*echarge, 0.0, &rate);
          add_Reaction8(gl, sum, fsub, dfsubdNAr, _Ybar(gl,eps)*fsec[0], _Ybar(gl,eps)*dfsecdNAr[0], &rate);
          /* the share of the secondary that the field collimates keeps its energy in the groups */
          Deltaepsc-=(1.0-fsec[0])*epssec*echarge;
          c+=dfsecdNAr[0]*epssec*echarge;
        }
        add_Q(sum, QB_GROUPLOSS, Deltaepsc, c, 0.0, &rate);
      }

      /* Reaction 9: e_b + e0 -> e_b' + e0, rate coefficient V_b*S_ee/(eps_b-eps_b'), Eq. (51), with b' the bulk where
         group b' has no energy; the bulk receives the energy of the drag, or the end energy of the electron, which then
         ionizes the gas through the fourth term of Reaction 8, Eqs. (52) and (53) */
      if (REACTION9 && N[speceminus]>0.0){
        See=_See(eps,Te,N[speceminus]);
        if (See>0.0){
          bp=gl->model.chem.coul_dest[b];
          Deltaeps=eps;
          if (bp>0){
            epsbp=_eps_group(gl,bp,phi);
            if (epsbp>0.0 && eps-epsbp>0.0) Deltaeps=eps-epsbp;
              else bp=0;
          }
          c=V/(Deltaeps*echarge);
          set_rate(&rate, c*See, N, b, speceminus);
          dTe=1e-4*Te;
          Seep=_See(eps,Te+dTe,N[speceminus]);
          Seem=_See(eps,Te-dTe,N[speceminus]);
          rate.dTe=c*(Seep-Seem)/(2.0*dTe)*N[b]*N[speceminus];
          add_W(sum, b, -1.0, 0.0, 0.0, &rate);
          add_W(sum, specegroup(bp), 1.0, 0.0, 0.0, &rate);
          if (bp>0){
            add_Q(sum, QB_BULKGAIN, Deltaeps*echarge, 0.0, 0.0, &rate);
          } else {
            add_Q(sum, QB_BULKGAIN, _epsend(gl,eps)*echarge, 0.0, 0.0, &rate);
            add_Reaction8(gl, sum, fsub, dfsubdNAr, _Y(gl,eps), 0.0, &rate);
          }
          add_Q(sum, QB_GROUPLOSS, Deltaeps*echarge, 0.0, 0.0, &rate);
        }
      }
    }

    /* Reaction 6: e_b -> e0, rate coefficient kturn_b of Eq. (55), capped by kturnmax;
       the field decelerates the group where En>0 since the electron charge is negative;
       a group at rest (eps<=0, level above the local potential) has no sink otherwise and is
       returned to the bulk at kturnmax whatever the field direction; the gain of the bulk is
       kept in the Jacobian although positive, so that the transfer is implicit on both sides:
       otherwise the bulk would receive kturn*dt times what the group loses in one iteration;
       the group gives the bulk its energy, Eq. (56) */
    if (REACTION6 && ((eps<epsborn && En>0.0) || eps<=0.0)){
      if (V>0.0) kturn=min(gl->model.chem.kturnmax,echarge*En/(emass*V));
        else kturn=gl->model.chem.kturnmax;
      set_rate(&rate, kturn, N, b, -1);
      add_W(sum, b, -1.0, 0.0, 0.0, &rate);
      sum->W[speceminus]+=_m(speceminus)*rate.omega;
      if (sum->JACOBIAN) sum->dWdrhok[speceminus][b]+=_m(speceminus)*kturn/_m(b);
      add_Q(sum, QB_BULKGAIN, eps*echarge, 0.0, 0.0, &rate);
      add_Q(sum, QB_GROUPLOSS, eps*echarge, 0.0, 0.0, &rate);
    }
  }

  /* Reaction 7: e0 + Ar -> e_j + Ar, rate coefficient g_j(phibirth_0)*k7, Eqs. (59) and (60), with
     phibirth_0=phi-epsbar; the electrons take epsbar from the bulk to the groups, Eq. (61) */
  if (REACTION7 && gl->model.chem.kfactReaction7>0.0){
    k7=_k7(gl, En, NAr, Te, &dk7dNAr);
    if (k7>0.0){
      dTe=1e-4*Te;
      dk7dTe=(_k7(gl, En, NAr, Te+dTe, &dummy)-_k7(gl, En, NAr, Te-dTe, &dummy))/(2.0*dTe);
      epsbar=1.5*kB*Te/echarge;
      find_g(gl, phi-epsbar, g, dgdphi);
      set_rate(&rate, k7, N, speceminus, specAr);
      add_to_rate_dN(&rate, specAr, dk7dNAr*N[speceminus]*NAr);
      rate.dTe=dk7dTe*N[speceminus]*NAr;
      add_W(sum, speceminus, -1.0, 0.0, 0.0, &rate);
      /* the birth potential depends on Te through Eq. (60) */
      for (j=1; j<nb; j++) add_W(sum, j, g[j], 0.0, -dgdphi[j]*1.5*kB/echarge, &rate);
      add_Q(sum, QB_BULKLOSS, epsbar*echarge, 0.0, 1.5*kB, &rate);
      add_Q(sum, QB_GROUPGAIN, epsbar*echarge, 0.0, 1.5*kB, &rate);
    }
  }

#ifdef TEST
  /* every reaction conserves the charge, to the roundoff error of the largest rate added to W, and the mass,
     to the precision of the molar masses in thermo (the one of Ar+ differs from the one of Ar minus the one of e-
     by 4e-8 of it) */
  {
    double summass,sumcharge;
    summass=0.0;
    sumcharge=0.0;
    for (k=0; k<ns; k++){
      summass+=sum->W[k];
      sumcharge+=sum->W[k]/_m(k)*_C(k);
    }
    if (fabs(summass)>1e-6*sum->nuomegamax*_m(specAr) || fabs(sumcharge)>1e-10*sum->nuomegamax*echarge)
      fatal_error("Mass or charge not conserved in find_W_Q_parent2026(): sum W=%E kg/m3s, sum W*C/m=%E C/m3s.",summass,sumcharge);
  }
#endif
}


void find_W ( np_t np, gl_t *gl, spec_t rhok, double T, double Te, double Tv, double Estar, double Qbeam, spec_t W ) {
  long k;
  sum_t sum;
  sum.JACOBIAN=FALSE;
  find_W_Q_parent2026(np, gl, rhok, T, Te, &sum);
  for (k=0; k<ns; k++) W[k]=sum.W[k];
}


void find_dW_dx ( np_t np, gl_t *gl, spec_t rhok, double T, double Te, double Tv,
                  double Estar, double Qbeam,
                  spec2_t dWdrhok, spec_t dWdT, spec_t dWdTe, spec_t dWdTv, spec_t dWdQbeam ) {
  long k,s;
  sum_t sum;
  sum.JACOBIAN=TRUE;
  find_W_Q_parent2026(np, gl, rhok, T, Te, &sum);
  for (k=0; k<ns; k++){
    dWdT[k]=sum.dWdT[k];
    dWdTe[k]=sum.dWdTe[k];
    dWdTv[k]=0.0;
    dWdQbeam[k]=0.0;
    for (s=0; s<ns; s++) dWdrhok[k][s]=sum.dWdrhok[k][s];
  }
}


/* energy source terms in W/m3 coming from the reactions of the ballistic electron model (see chem.hh): the bulk
   electron energy equation, Eq. (64), receives Q[QB_BULKGAIN]-Q[QB_BULKLOSS]; the kinetic energy of the groups is
   not part of the total energy, which receives Q[QB_GROUPLOSS]-Q[QB_GROUPGAIN];
   if JACOBIAN is TRUE, dQdrhok, dQdT and dQdTe are their derivatives with respect to rhok, T and Te, not clipped */
void find_Q_ballistic(np_t np, gl_t *gl, spec_t rhok, double T, double Te, bool JACOBIAN,
                       double *Q, spec_t *dQdrhok, double *dQdT, double *dQdTe){
  long k,n;
  sum_t sum;
  sum.JACOBIAN=JACOBIAN;
  find_W_Q_parent2026(np, gl, rhok, T, Te, &sum);
  for (n=0; n<numQballistic; n++){
    Q[n]=sum.Q[n];
    dQdT[n]=sum.dQdT[n];
    dQdTe[n]=sum.dQdTe[n];
    if (JACOBIAN) for (k=0; k<ns; k++) dQdrhok[n][k]=sum.dQdN[n][k]/_m(k);
  }
}


/* the energy exchanged by the bulk electrons in collisions is not given through Qei with this model:
   it is given by find_Q_ballistic() and by the relaxation term of the TEMODEL of the fluid module */
void find_Qei(np_t np, gl_t *gl, spec_t rhok, double Estar, double Te, double *Qei){
  *Qei=0.0;
}


void find_dQei_dx(np_t np, gl_t *gl, spec_t rhok, double Estar, double Te, spec_t dQeidrhok, double *dQeidTe){
  long spec;
  for (spec=0; spec<ns; spec++) dQeidrhok[spec]=0.0;
  *dQeidTe=0.0;
}
