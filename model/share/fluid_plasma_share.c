// SPDX-License-Identifier: BSD-2-Clause
/*
Copyright 2015-2018,2020,2021,2026 Bernard Parent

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

#include <model/share/fluid_plasma_share.h>
#include <model/share/fluid_share.h>
#include <model/share/emfield_share.h>
#include <model/fluid/_fluid.h>
#include <model/thermo/_thermo.h>
#include <model/transport/_transport.h>
#include <model/emfield/_emfield.h>
#include <model/chem/_chem.h>
#include <model/metrics/_metrics.h>
#include <model/beam/_beam.h>
#include <model/fluid/.active/fluid.h>
#include <model/share/model_share.h>
#include <model/share/fluid_vib.h>
#include <model/thermo/_generic/electronimpact.h>
#include <src/control.h>
#include <src/bdry.h>


#ifdef _FLUID_PLASMA

double _betan(long k){
  double betan;
  if (speciestype[k]==SPECIES_NEUTRAL) betan=1.0; else betan=0.0;
  return(betan);
}

double _betai(long k){
  double betai;
  if (speciestype[k]==SPECIES_IONMINUS || speciestype[k]==SPECIES_IONPLUS) betai=1.0; else betai=0.0;
  return(betai);
}



/* determines whether the gauss's law terms are added to the continuity equations */
double _betag(gl_t *gl, long k){  
  return(gl->model.fluid.betag[k]);
}


double _betaplus(long k){
  double betaplus;
  if (speciestype[k]==SPECIES_IONPLUS) betaplus=1.0; else betaplus=0.0;
  return(betaplus);
}


double _betaa(gl_t *gl, long k){
  return(gl->model.fluid.betaa[k]);
}


double _rhoc(np_t np, gl_t *gl){
  double rhoc;
  long spec;
  rhoc=0.0;
  for (spec=0; spec<ns; spec++){
    rhoc+=_C(spec)*_Nk(np, gl, spec);
  }

  return(rhoc);
}


#define Ethresholdbdry 1e-2

bool is_bdry_cathode(np_t *np, gl_t *gl, long lA, long lB, long lC,
                     long theta, long thetasgn){
  bool CATHODE;
  double dphi,dwall,fact_cathode,Nminus,Nplus;
  long dim,spec;

  CATHODE=FALSE;

  dwall=0.0;
  for (dim=0; dim<nd; dim++){
    dwall=dwall+sqr(np[lB].bs->x[dim]-np[lA].bs->x[dim]);
  }
  assert_np(np[lA],dwall>0.0e0);
  dwall=sqrt(dwall);


  Nminus=0.0;
  Nplus=0.0;
  for (spec=0; spec<ns; spec++){
    if (_Charge_number(spec)<0) Nminus+=_Nk(np[lA],gl,spec);
    if (_Charge_number(spec)>0) Nplus+=_Nk(np[lA],gl,spec);
  }
  if (Nplus>Nminus) fact_cathode=1.0; else fact_cathode=0.0;

// Approach 1
/*
  dphi=minmod(_phi(np[lA],gl)-_phi(np[lB],gl),_phi(np[lB],gl)-_phi(np[lC],gl));
*/


// Approach 2
  dphi=2.0*(_phi(np[lA],gl)-_phi(np[lB],gl));
  dphi+=_phi(np[lB],gl)-_phi(np[lC],gl);
  for (dim=0; dim<nd; dim++){
    if (dim!=theta) dphi+=1.0*(_phi(np[_al(gl,lA,dim,+1)],gl)-_phi(np[_al(gl,lB,dim,+1)],gl));
    if (dim!=theta) dphi+=1.0*(_phi(np[_al(gl,lA,dim,-1)],gl)-_phi(np[_al(gl,lB,dim,-1)],gl));
  }
  dphi/=(3.0+((double)nd-1.0)*2.0);


// Approach 3

/*  double dphi1,dphi2;
  dphi1=2.0*(_phi(np[lA],gl)-_phi(np[lB],gl));
  for (dim=0; dim<nd; dim++){
    if (dim!=theta) dphi1+=1.0*(_phi(np[_al(gl,lA,dim,+1)],gl)-_phi(np[_al(gl,lB,dim,+1)],gl));
    if (dim!=theta) dphi1+=1.0*(_phi(np[_al(gl,lA,dim,-1)],gl)-_phi(np[_al(gl,lB,dim,-1)],gl));
  }
  dphi1/=(2.0+((double)nd-1.0)*2.0);

  dphi2=2.0*(_phi(np[lB],gl)-_phi(np[lC],gl));
  for (dim=0; dim<nd; dim++){
    if (dim!=theta) dphi2+=1.0*(_phi(np[_al(gl,lB,dim,+1)],gl)-_phi(np[_al(gl,lC,dim,+1)],gl));
    if (dim!=theta) dphi2+=1.0*(_phi(np[_al(gl,lB,dim,-1)],gl)-_phi(np[_al(gl,lC,dim,-1)],gl));
  }
  dphi2/=(2.0+((double)nd-1.0)*2.0);
  dphi1=minmod(dphi1,dphi2);
  dphi2=minmod(_phi(np[lA],gl)-_phi(np[lB],gl),_phi(np[lB],gl)-_phi(np[lC],gl));
  dphi=minmod(dphi1,dphi2);
*/


  if (dphi<Ethresholdbdry*dwall*fact_cathode) CATHODE=TRUE;


  return(CATHODE);
}



/* conditioned conductivity (must not be zero because some terms are divided by sigma_positive) */ 
double _sigma_positive(np_t *np, gl_t *gl, long l){
  double sigma_positive,sigma;
  sigma=_sigma(np,gl,l);
  sigma_positive=max(sigma,gl->model.fluid.sigmadiv);
  return(sigma_positive);
}



double _alpha(np_t *np, gl_t *gl, long l, long k, long r){
  double alpha,sigma_positive;
  sigma_positive=_sigma_positive(np,gl,l);
  alpha=_m(k)/_m(r)*(_delta(r,k)+_betaa(gl,k)*_C(r)*_mu(np,gl,l,k)*_Nk(np[l],gl,k)/sigma_positive);
  return(alpha);
}


void find_alpha(np_t *np, gl_t *gl, long l, spec2_t alpha){
  long k,r;
  double sigma,muk,Nk;
  sigma=_sigma_positive(np,gl,l);
  for (k=0; k<ns; k++){
    muk=_mu(np,gl,l,k);
    Nk=_Nk(np[l],gl,k);
    for (r=0; r<ns; r++){
      alpha[k][r]=_calM(k)/_calM(r)*(_delta(r,k)+_betaa(gl,k)*_C(r)*muk*Nk/sigma);
      
    }
#ifndef NDEBUG
    if (alpha[k][k]<=0.0){
      wfprintf(stderr,"alpha[%ld][%ld]=%E   \n",k,k,alpha[k][k]);
      wfprintf(stderr,"mu_k=%E N_k=%E betaa_k=%E C_k=%E \n",_mu(np,gl,l,k),_Nk(np[l],gl,k),_betaa(gl,k),_C(k));
      wfprintf(stderr," sigma=%E betaa_k*C_k*mu_k*N_k=%E\n",sigma,_betaa(gl,k)*_C(k)*_mu(np,gl,l,k)*_Nk(np[l],gl,k));
      fatal_error("alpha[k][k] is negative at node i=%ld j=%ld k=%ld.",_i(l,gl,0),_i(l,gl,1),_i(l,gl,2));
    }
#endif
  }
  
}


void find_Z(np_t *np, gl_t *gl, long l, sqmat_t Z) {
  long row,col;
  spec2_t alpha;
  find_alpha(np, gl, l, alpha);
  set_matrix_to_identity(Z);
  for (row=0; row<ns; row++){
    for (col=0; col<ns; col++){
      Z[row][col]=alpha[row][col];
    }
  }

}


void find_dZU_dU(np_t *np, gl_t *gl, long l, sqmat_t dZU_dU){
  double sigma;
  long k,r,m;
  spec_t mu,rhok,dsigma_drhom;
  sigma=_sigma_positive(np,gl,l);
  for (k=0; k<ns; k++){
    mu[k]=_mu(np,gl,l,k);
    rhok[k]=_rhok(np[l],k);
    dsigma_drhom[k]=_C(k)*mu[k]/_m(k);
  }

  set_matrix_to_identity(dZU_dU);


  for (k=0; k<ns; k++){
    for (r=0; r<ns; r++){
      /* wrt rhok[k] */
      dZU_dU[k][k]+=1.0/_m(r)*_betaa(gl,k)*_C(r)*mu[k]/sigma*rhok[r];
      /* wrt rhok[r] */
      dZU_dU[k][r]+=1.0/_m(r)*_betaa(gl,k)*_C(r)*mu[k]*rhok[k]/sigma;
      /* wrt sigma */
      for (m=0; m<ns; m++){
        dZU_dU[k][m]+=-1.0/_m(r)*_betaa(gl,k)*_C(r)*mu[k]*rhok[k]/sqr(sigma)*rhok[r]*dsigma_drhom[m]; 
      }
    }
  }

}


void find_LambdaZ(np_t *np, gl_t *gl, long l, sqmat_t LambdaZ) {
  long r,k;
  double sigma;
  sigma=_sigma_positive(np,gl,l);
  set_matrix_to_identity(LambdaZ);
  for (k=0; k<ns; k++){
    for (r=0; r<ns; r++){
      LambdaZ[k][k]+=1.0/_m(r)*_betaa(gl,k)*_C(r)*_mu(np,gl,l,k)/sigma*_rhok(np[l],r);
    }
  }

}



void find_Y1star_at_interface(np_t *np, gl_t *gl, long lL, long lR, long theta, flux_t Ystar){
  double Estar;
  long spec, flux;
  metrics_t metrics;
  find_metrics_at_interface(np,gl,lL,lR,theta,&metrics);
  find_Estar_at_interface(np, gl, lL, lR, theta, &Estar);

  for (flux=0; flux<nf; flux++){
    Ystar[flux]=0.0;
  }

  for (spec=0; spec<ns; spec++){
    Ystar[spec]=metrics.Omega*Estar*_betag(gl,spec);  
  }

}



void find_Y2star_at_interface(np_t *np, gl_t *gl, long lL, long lR, long theta, flux_t Ystar){
  double Jstar;
  long spec, flux;
  metrics_t metrics;
  find_metrics_at_interface(np,gl,lL,lR,theta,&metrics);
  find_Jstar_at_interface(np, gl, lL, lR, theta, &Jstar);

  for (flux=0; flux<nf; flux++){
    Ystar[flux]=0.0;
  }

  for (spec=0; spec<ns; spec++){
    Ystar[spec]=-metrics.Omega*Jstar*_betaa(gl,spec);  
  }

}


/* drift velocity of species spec towards the boundary plane at lA, extrapolated from lB and lC; positive towards the wall */
double _Vk_drift_perp_to_bdry(np_t *np, gl_t *gl, long lA, long lB, long lC, long theta, long thetasgn, long spec){
  EXM_vec3D_t Vk,Vk_m1,Vk_m2;
  double Vkperp;
  long dim;
  dim_t n;
  assert(spec<ncs);
  find_Vk_drift(np, gl, lC, spec, Vk_m2);
  find_Vk_drift(np, gl, lB, spec, Vk_m1);
  for (dim=0; dim<3; dim++) Vk[dim]=-Vk_m2[dim]+2.0*Vk_m1[dim];
  if (!find_unit_vector_normal_to_boundary_plane(np, gl, lA, lB, lC, TYPELEVEL_FLUID_WORK, n)) fatal_error("Problem finding n in _Vk_drift_perp_to_bdry() in fluid_plasma_share.c");
  Vkperp=0.0;
  for (dim=0; dim<nd; dim++) Vkperp-=Vk[dim]*n[dim];
  return(Vkperp);
}


#endif



/* Ballistic electron model of Parent and Perry, arXiv:2610.02139, 2026 [parent2026]: 
   the parts of the model that do not depend on the gas, shared by the plasma fluid modules; the reactions and their
   energy source terms are in the chem module; see fluid_plasma_share.h for what the chem and fluid modules must provide */

#if defined(_CHEM_BALLISTIC) && defined(_FLUID_PLASMA)

/* sets np.bs->ballisticline, the unit vector along the line followed by the ballistic electrons, at the fluid nodes of the zone.
   The lines are straight and start from the wall nodes of the cathode zone. They are normal to the cathode, except at a distance
   s<d from its edges, where they are tilted away from it by the angle A*(1-sqrt(s/d))^2.5, with d the sheath thickness in m,
   A=min(beta,47.5deg*sqrt(sin(beta/2))), and beta the angle between the normal to the cathode and the wall that follows the edge
   (90deg for a flat wall, 180deg for a cathode on top of a body). A convex corner with the cathode on both sides is an edge
   followed by a wall along the bisector. In 3D, the tilts due to all the elements of the edges are summed.
   Where several lines cross, the shortest prevails; where there is none, the line comes from the closest point of the cathode */
void find_ballisticlines_from_cathode(np_t *np, gl_t *gl, zone_t zone, zone_t cathode, double d){
  typedef struct {
    double WALL;                      /* 1 for a wall node of the cathode, 0 otherwise */
    EXM_vec3D_t x,N,D;                /* position, unit normal, unit vector along the line */
    EXM_vec3D_t n;                    /* unit normal to the part of the wall next to the node on the side + of i, j, k */
    EXM_vec3D_t f[nd][nd],m[nd][nd];  /* edge of the face on the side theta of the node, left along dim: unit normal, and unit
                                         vector leaving the cathode times A */
    EXM_vec3D_t e[nd];                /* unit normal to the symmetry plane or the wall on which the cathode ends along dim */
  } start_t;
  start_t *start,*A,*B,*C,*E;
  EXM_vec3D_t x,r,t,u,p[2][3];
  zone_t cathodelocal;
  dim_t n;
  long i,j,k,l,lF,lin,lout,cnt,num,m,m2,dim,dim2,theta,sgn,s,step[3];
  double alpha,beta,dist,distmin,w,wsum,a11,a12,a22,b1,b2,f1,f2;
  bool FOUND;
  int REACHED;
#ifdef _3D
  long dim3;
#endif

  /* the wall nodes of the cathode zone, surrounded by one layer of unused elements */
  step[2]=if3DL(1)ifn3DL(0);
  step[1]=if3DL((cathode.ke-cathode.ks+3))ifn3DL(1);
  step[0]=step[1]*(cathode.je-cathode.js+3);
  num=step[0]*(cathode.ie-cathode.is+3);
  start=(start_t *)calloc(num,sizeof(start_t));
  if (start==NULL) fatal_error("Not enough memory in find_ballisticlines_from_cathode().");
  #define _start(i,j,k) (start+(i-cathode.is+1)*step[0]+(j-cathode.js+1)*step[1]+(k-cathode.ks+1)*step[2])
  #define is_cathode(l) (is_node_bdry(np[l],TYPELEVEL_FLUID) && is_node_in_zone_2(l,gl,cathode))

  find_zone_intersection(cathode,gl->domain,&cathodelocal);
  for_ijk(cathodelocal,is,js,ks,ie,je,ke){
    l=_ai(gl,i,j,k);
    if (is_node_inner(np[l],TYPELEVEL_FLUID)) fatal_error("The cathode zone given to FindBallisticElectronLinesFromCathode() "
      "includes the inner node %ld"if2DL(",%ld")if3DL(",%ld")"; it must hold only boundary nodes and unused nodes.",i,j,k);
    if (!is_cathode(l)) continue;
    A=_start(i,j,k);
    A->WALL=1.0;
    for (dim=0; dim<nd; dim++) A->x[dim]=_x(np[l],dim);
    /* normal, if the node isn't on a corner, and if the wall on the side + is part of the cathode */
    FOUND=is_node_bdry_with_single_direc(np,gl,l,TYPELEVEL_FLUID) && find_bdry_direc(np,gl,l,TYPELEVEL_FLUID,&theta,&sgn);
    for (dim=0; dim<nd; dim++) if (is_node_bdry(np[_al(gl,l,dim,+1)],TYPELEVEL_FLUID) && !is_cathode(_al(gl,l,dim,+1))) FOUND=FALSE;
    if (FOUND && find_unit_vector_normal_to_boundary_plane(np,gl,l,_al(gl,l,theta,sgn),_al(gl,l,theta,2*sgn),TYPELEVEL_FLUID,n)){
      for (dim=0; dim<nd; dim++) A->n[dim]=n[dim];
    }
    /* edges, where the node after l along dim isn't part of the cathode */
    for (theta=0; theta<nd; theta++) for (sgn=-1; sgn<=1; sgn+=2) for (dim=0; dim<nd; dim++) for (s=-1; s<=1; s+=2){
      lF=_al(gl,l,theta,sgn);
      lin=_al(gl,l,dim,-s);
      lout=_al(gl,l,dim,+s);
      if (dim==theta || !is_node_valid(np[lF],TYPELEVEL_FLUID) || is_cathode(lF) || !is_cathode(lin) || is_cathode(lout)) continue;
      FOUND=is_node_valid(np[lout],TYPELEVEL_FLUID);
      if (is_node_valid(np[_al(gl,l,theta,-sgn)],TYPELEVEL_FLUID)) lout=_al(gl,l,theta,-sgn);
      for (dim2=0; dim2<3; dim2++){
        r[dim2]=dim2<nd?_x(np[l],dim2)-_x(np[lin],dim2):0.0;
        u[dim2]=dim2<nd?_x(np[lout],dim2)-_x(np[l],dim2):0.0;
        t[dim2]=dim2<nd?_x(np[lF],dim2)-_x(np[l],dim2):0.0;
      }
#ifdef _3D
      /* r must be normal to the edge */
      dim3=3-theta-dim;
      for (dim2=0; dim2<3; dim2++) x[dim2]=_x(np[_al(gl,l,dim3,is_cathode(_al(gl,l,dim3,+1))?+1:0)],dim2)
                                          -_x(np[_al(gl,l,dim3,is_cathode(_al(gl,l,dim3,-1))?-1:0)],dim2);
      w=EXM_dot_product(r,x)/notzero(EXM_dot_product(x,x),1e-99);
      for (dim2=0; dim2<3; dim2++) r[dim2]-=w*x[dim2];
#endif
      EXM_normalize_vector(r,r);
      if (FOUND) {
        w=EXM_dot_product(t,r);
        for (dim2=0; dim2<3; dim2++) t[dim2]-=w*r[dim2];
        EXM_normalize_vector(t,A->f[theta][dim]);
        EXM_normalize_vector(u,u);
        beta=acos(max(-1.0,min(1.0,EXM_dot_product(A->f[theta][dim],u))));
        if (is_cathode(lout)) beta=max(0.0,0.5*beta-0.25*pi);
        for (dim2=0; dim2<3; dim2++) A->m[theta][dim][dim2]=r[dim2]*min(beta,47.5*pi/180.0*sqrt(sin(0.5*beta)));
      } else {
        for (dim2=0; dim2<3; dim2++) A->e[dim][dim2]=r[dim2];
      }
    }
  }
#ifdef DISTMPI
  MPI_Allreduce(MPI_IN_PLACE,start,num*sizeof(start_t)/sizeof(double),MPI_DOUBLE,MPI_SUM,MPI_COMM_WORLD);
#endif

  /* lines at the wall nodes of the cathode */
#ifdef OPENMPTHREADS
#pragma omp parallel for private(cnt,A,B,C,m,m2,s,dim,theta,r,t,u,x,alpha,dist,distmin,w,wsum) schedule(dynamic)
#endif
  for (cnt=0; cnt<num; cnt++){
    A=start+cnt;
    if (A->WALL==0.0) continue;
    /* average of the normals on the sides + and - of the node or, where they are unknown (edges and corners), of those of the
       closest nodes B */
    for (dim=0; dim<3; dim++) x[dim]=0.0;
    for (s=0; s<=nd && EXM_vector_magnitude(x)==0.0; s++){
      for (m=0; m<27; m++) for (m2=0; m2<8; m2++){
        if (labs(m%3-1)+labs(m/3%3-1)+labs(m/9-1)!=s || (m%3!=1 && m2%2) || (m/3%3!=1 && m2/2%2) || (m/9!=1 && m2/4)) continue;
        B=A+(m%3-1)*step[0]+(m/3%3-1)*step[1]+(m/9-1)*step[2];
        C=B-(m2%2)*step[0]-(m2/2%2)*step[1]-(m2/4)*step[2];
        if (EXM_dot_product(B->n,C->n)>0.5) for (dim=0; dim<3; dim++) x[dim]+=C->n[dim];
      }
    }
    if (EXM_vector_magnitude(x)==0.0) fatal_error("The cathode given to FindBallisticElectronLinesFromCathode() must have at least 2 nodes along each side of its walls.");
    EXM_normalize_vector(x,x);
    for (dim=0; dim<3; dim++){
      A->N[dim]=x[dim];
      t[dim]=0.0;
    }
    wsum=0.0;
    distmin=1.0;
    for (B=start; B<start+num; B++) if (B->WALL>0.0) for (theta=0; theta<nd; theta++) for (m=0; m<nd; m++){
      if (EXM_dot_product(B->f[theta][m],A->N)<0.5) continue;
      /* in 3D, integrate along the edge between B and its two neighbors C, with points clustered at B; the weight is such that
         the result is the one in 2D if the edge is straight */
      for (s=0; s<if3DL(8)ifn3DL(1); s++){
        C=B+(s/4*2-1)*step[3-theta-m];
        w=if3DL((s%4+0.5)/4.0)ifn3DL(0.0);
        for (dim=0; dim<3; dim++){
          u[dim]=(A->x[dim]-B->x[dim])/d;
          x[dim]=(C->x[dim]-B->x[dim])/d;
          r[dim]=u[dim]-0.5*w*w*x[dim];
        }
        dist=EXM_vector_magnitude(r);
        if (C->WALL==0.0 || dist>=1.0) continue;
        distmin=min(distmin,EXM_vector_magnitude(u));
        w=if3DL(0.25*w*EXM_vector_magnitude(x)*1.0917/sqrt(dist)*pow(1.0-pow(dist,0.3406),2.0405))ifn3DL(pow(1.0-sqrt(dist),2.5));
        wsum+=w;
        for (dim=0; dim<nd; dim++) t[dim]+=w*B->m[theta][m][dim];
      }
    }
    /* the edge may continue beyond a symmetry plane */
    if (wsum>0.0) for (dim=0; dim<nd; dim++) t[dim]*=max(1.0,pow(1.0-sqrt(distmin),2.5)/wsum);
    /* no tilt along the normals to the cathode and to the symmetry planes */
    for (m=0; m<=nd; m++){
      for (dim=0; dim<3; dim++) x[dim]=m<nd?A->e[m][dim]:A->N[dim];
      w=EXM_dot_product(t,x);
      for (dim=0; dim<3; dim++) t[dim]-=w*x[dim];
    }
    alpha=EXM_vector_magnitude(t);
    for (dim=0; dim<3; dim++) A->D[dim]=cos(alpha)*A->N[dim]+sin(alpha)*t[dim]/notzero(alpha,1e-99);
  }

  /* line of each fluid node */
  find_zone_intersection(zone,gl->domain_lim,&zone);
#ifdef OPENMPTHREADS
#pragma omp parallel for private(i,j,k,l,A,B,C,E,m,m2,s,dim,cnt,REACHED,p,r,t,u,w,a11,a12,a22,b1,b2,f1,f2,dist,distmin) schedule(dynamic)
#endif
  for (i=zone.is; i<=zone.ie; i++) for_2DL(j,zone.js,zone.je) for_3DL(k,zone.ks,zone.ke){
    l=_ai(gl,i,j,k);
    if (!is_node_valid(np[l],TYPELEVEL_FLUID)) continue;
    if (is_cathode(l)){
      for (dim=0; dim<nd; dim++) np[l].bs->ballisticline[dim]=_start(i,j,k)->D[dim];
      continue;
    }
    distmin=1e99;
    /* search the triangles ABC of the cathode (in 2D, C=A) for the point A+f1*(B-A)+f2*(C-A) from which starts the line that
       reaches the node (REACHED=TRUE), or that is the closest to the node (REACHED=FALSE) */
    for (A=start; A<start+num; A++) if (A->WALL>0.0) for (m=0; m<2; m++) for (m2=m+1; m2<3; m2++) for (s=0; s<4; s++){
      B=A+(s%2*2-1)*step[m];
      C=A+(s/2*2-1)*step[m2];
      if (B->WALL*C->WALL*(B+(C-A))->WALL==0.0) continue;
      for (cnt=0; cnt<3; cnt++){
        E=cnt==0?A:(cnt==1?B:C);
        /* vectors from the corner to the node, and from the line to the node in the plane normal to A->N */
        for (dim=0; dim<3; dim++) p[FALSE][cnt][dim]=(dim<nd?_x(np[l],dim):0.0)-E->x[dim];
        w=EXM_dot_product(p[FALSE][cnt],A->N)/max(1e-3,EXM_dot_product(E->D,A->N));
        for (dim=0; dim<3; dim++) p[TRUE][cnt][dim]=p[FALSE][cnt][dim]-w*E->D[dim];
      }
      for (REACHED=FALSE; REACHED<=TRUE; REACHED++){
        for (dim=0; dim<3; dim++){
          t[dim]=p[REACHED][0][dim]-p[REACHED][1][dim];
          u[dim]=p[REACHED][0][dim]-p[REACHED][2][dim];
        }
        a11=notzero(EXM_dot_product(t,t),1e-99);
        a12=EXM_dot_product(t,u);
        a22=if3DL(notzero(EXM_dot_product(u,u),1e-99))ifn3DL(1.0);
        b1=EXM_dot_product(t,p[REACHED][0]);
        b2=EXM_dot_product(u,p[REACHED][0]);
        f1=max(0.0,min(1.0,(a22*b1-a12*b2)/notzero(a11*a22-a12*a12,1e-99)));
        f2=max(0.0,min(1.0-f1,(b2-f1*a12)/a22));
        f1=max(0.0,min(1.0-f2,(b1-f2*a12)/a11));
        for (dim=0; dim<3; dim++){
          r[dim]=p[REACHED][0][dim]-f1*t[dim]-f2*u[dim];
          u[dim]=p[FALSE][0][dim]-f1*(B->x[dim]-A->x[dim])-f2*(C->x[dim]-A->x[dim]);
        }
        dist=EXM_vector_magnitude(u);
        if (REACHED && (EXM_vector_magnitude(r)>1e-3*dist || EXM_dot_product(p[FALSE][0],A->N)<0.0)) continue;
        if (!REACHED) dist+=1e10; /* any line that reaches the node has the priority */
        if (dist<distmin){
          distmin=dist;
          EXM_normalize_vector(u,u);
          for (dim=0; dim<nd; dim++) np[l].bs->ballisticline[dim]=u[dim];
        }
      }
    }
  }
  free(start);
}


/* dimensionless offset xi_j of the mean group potential, Eqs. (98) and (99) */
static double _xi(gl_t *gl, long j, double phi){
  double y,z,r,xi;
  y=(phi-gl->model.chem.phimid[j])/gl->model.chem.Deltaphi[j];
  /* group 1 has no less energetic window: phi should not exceed phigauge; if it does, xi is held */
  if (j==1) y=min(y,0.5);
  r=gl->model.chem.r[j];
  z=y-0.5;
  if (j<nb-1){
    if (y<=-0.5) xi=-0.5;
      else if (y<=0.5) xi=(4.0*y-1.0)/6.0;
      else if (z<=r) xi=(r+6.0*r*z+6.0*r*z*z-3.0*z*z-4.0*z*z*z)/(6.0*(r+2.0*r*z-z*z));
      else xi=(1.0+2.0*r)/6.0;
  } else {
    if (y<=-0.5) xi=-0.5;
      else if (y<=0.5) xi=(2.0*y-1.0)/4.0;
      else if (z<=r) xi=(6.0*r*z+6.0*r*z*z-3.0*z*z-4.0*z*z*z)/(6.0*(2.0*r+2.0*r*z-z*z));
      else xi=r*(3.0+2.0*r)/(6.0*(2.0+r));
  }
  return(xi);
}


/* mean group potential in V, Eq. (22), and phi_nb=phi_emit for the emission group */
double _phibar(gl_t *gl, long j, double phi){
  double phibar;
  if (j==nb) phibar=gl->model.chem.phiemit;
    else phibar=gl->model.chem.phimid[j]+gl->model.chem.Deltaphi[j]*_xi(gl,j,phi);
  return(phibar);
}


/* kinetic energy of group j=1..nb in eV at the potential phi, Eq. (7) */
double _eps_group(gl_t *gl, long j, double phi){
  return(max(0.0,phi-_phibar(gl,j,phi)));
}


/* speed of group j=1..nb in m/s at the potential phi, Eq. (8) */
static double _Ve_group(gl_t *gl, long j, double phi){
  return(sqrt(2.0*_eps_group(gl,j,phi)*echarge/emass));
}


/* TRUE if spec is one of the ballistic electron groups 1..nb (parent2026) */
bool _is_ballistic_group(long spec){
  return(spec>=0 && spec<ns && speciestype[spec]==SPECIES_ELECTRON && spec!=speceminus);
}


/* contravariant speed V_eb n.X of the ballistic group spec at node l along theta, given the metrics X[dim]=X_theta,dim; the
   group travels at the speed of Eq. (8) of parent2026 along the unit vector n=np[l].bs->ballisticline */
static double _Vstar_ballistic_group(np_t *np, gl_t *gl, long l, long spec, double *X){
  double nstar;
  long dim;
  nstar=0.0;
  for (dim=0; dim<nd; dim++) nstar+=np[l].bs->ballisticline[dim]*X[dim];
  return(_Ve_group(gl,spec,_phi(np[l],gl))*nstar);
}


/* contravariant current of the ballistic groups (beam convection only) between node l and node _al(gl,l,theta,+1),
   each of the two nodes giving only what leaves it through the interface, as the lines may diverge or converge; added to the total current in _Jtstar_interface() so that the Ohm-based
   potential equation sees the beams; it is not part of _Jstar_interface(), so E.J does not include the work done
   on the groups, whose energy reaches the total energy through Qbeam and the thresholds instead */
double _Jstar_ballistic_groups_interface(np_t *np, gl_t *gl, metrics_t metrics, long l, long theta){
  long k,lR;
  double Jstar;

  lR=_al(gl,l,theta,+1);
  Jstar=0.0;
  if (is_node_valid(np[l],TYPELEVEL_FLUID) && is_node_valid(np[lR],TYPELEVEL_FLUID)){
    for (k=0; k<ncs; k++){
      if (_is_ballistic_group(k)) 
        Jstar+=_C(k)*(max(0.0,_Vstar_ballistic_group(np,gl,l,k,metrics.X2[theta]))*_Nk(np[l],gl,k)
                     +min(0.0,_Vstar_ballistic_group(np,gl,lR,k,metrics.X2[theta]))*_Nk(np[lR],gl,k));
    }
  }
  return(Jstar);
}


/* divergence of the current of the ballistic groups at node l, in A/m3, discretized as in the Ohm-based
   potential equation (interface currents of _Jtstar_interface(), zero at the dielectric boundaries) */
static double _divJb(np_t *np, gl_t *gl, long l){
  long theta,lL;
  double divJb;
  metrics_t metrics;

  divJb=0.0;
  for (theta=0; theta<nd; theta++){
    lL=_al(gl,l,theta,-1);
    find_metrics_at_interface(np,gl,l,_al(gl,l,theta,+1),theta,&metrics);
    if (!is_node_bdry_dielectric(np[l]) && !is_node_bdry_dielectric(np[_al(gl,l,theta,+1)]))
      divJb+=_Jstar_ballistic_groups_interface(np,gl,metrics,l,theta)*metrics.Omega;
    find_metrics_at_interface(np,gl,lL,l,theta,&metrics);
    if (!is_node_bdry_dielectric(np[lL]) && !is_node_bdry_dielectric(np[l]))
      divJb-=_Jstar_ballistic_groups_interface(np,gl,metrics,lL,theta)*metrics.Omega;
  }
  return(divJb/_Omega(np[l],gl));
}


/* reads the parameters of the fluid module specific to the ballistic electron model and checks the others; called once
   the other parameters of the fluid module are read */
void read_model_fluid_actions_ballistic(SOAP_codex_t *codex, gl_t *gl){
  find_double_var_from_codex(codex,"chibmin",&gl->model.fluid.chibmin);
  if (gl->model.fluid.INCLUDE_E_EFFECTS_ON_ELECTRON_MOBILITY)
    SOAP_fatal_error(codex,"INCLUDE_E_EFFECTS_ON_ELECTRON_MOBILITY must be set to NO with the ballistic electron model: the mobility of the bulk electrons is a function of Te, and the ballistic groups have none.");
}


/* beam convection of the ballistic groups, added to the matrix Dstar of find_Dstarmat() */
static void add_Dstarmat_ballistic_groups(np_t *np, gl_t *gl, long l, long theta, sqmat_t Dstar){
  double X[nd];
  long dim,k;
  for (dim=0; dim<nd; dim++) X[dim]=_X(np[l],theta,dim);
  for (k=0; k<ncs; k++){
    if (_is_ballistic_group(k)) Dstar[k][k]+=_Vstar_ballistic_group(np,gl,l,k,X);
  }
}


/* at a boundary node, only the beam convection of the ballistic groups is kept in Dstar: it carries the emission
   group from the cathode into the domain */
static void set_Dstarmat_to_zero_except_ballistic_groups(sqmat_t Dstar){
  long row,col;
  for (row=0; row<nf; row++){
    for (col=0; col<nf; col++){
      if (row!=col || !_is_ballistic_group(row)) Dstar[row][col]=0.0;
    }
  }
}


/* beam convection of the ballistic groups at the interface between lL and lR, added to the vector Dstar of
   find_Dstar_interface(): the speed that gives the flux of _Jstar_ballistic_groups_interface() once multiplied by the density
   of the upwind node */
static void add_Dstar_interface_ballistic_groups(np_t *np, gl_t *gl, long lL, long lR, metrics_t metrics, long theta, flux_t Dstar){
  double VstarN,Nk;
  long k;
  for (k=0; k<ncs; k++){
    if (_is_ballistic_group(k)) {
      VstarN=max(0.0,_Vstar_ballistic_group(np,gl,lL,k,metrics.X2[theta]))*_Nk(np[lL],gl,k)
            +min(0.0,_Vstar_ballistic_group(np,gl,lR,k,metrics.X2[theta]))*_Nk(np[lR],gl,k);
      Nk=_Nk(np[VstarN>=0.0?lL:lR],gl,k);
      if (Nk>0.0) Dstar[k]+=VstarN/Nk;
    }
  }
}


/* beam convection of the ballistic groups at node l, added to the vector Dstar of find_Dstar() */
static void add_Dstar_ballistic_groups(np_t *np, gl_t *gl, long l, metrics_t metricsint, long theta, flux_t Dstar){
  long k;
  for (k=0; k<ncs; k++){
    if (_is_ballistic_group(k)) Dstar[k]+=_Vstar_ballistic_group(np,gl,l,k,metricsint.X2[theta]);
  }
}

#endif



/* functions formerly in the fluid_plasma.c of _Navier-Stokes_plasma and _Favre-Reynolds_plasma */

#if defined(_FLUID_PLASMA) && defined(_FLUID_NEUTRALSTRANSPORT)

double _Te_local(np_t *np, gl_t *gl, long l, double Temin){
  double Te,EoverN,Emag;
  spec_t rhok;

  Emag=_Eemag_smoothed(np,gl,l);
  EoverN=Emag/_Nn(np[l],gl);
  find_rhok(np[l],rhok);
  Te=_Te_from_rhok_EoverN(rhok, EoverN);
  Te=max(Te,Temin);

  return(Te);
}


double _Tk(np_t *np, gl_t *gl, long l, long spec){
  double Tk;
  if (spec==speceminus) Tk=_Te(np[l]); else Tk=_T(np[l],gl);
  return(Tk);
}


double _Pkmem(np_t *np, gl_t *gl, long l, long spec){
  double Nk,Tk;    
  Nk=_Nk(np[l],gl,spec);
  Tk=_Tk(np,gl,l,spec);
  return(kB*Tk*Nk); 
}


double _Pk(np_t *np, gl_t *gl, long l, long spec){
  double Pk;
  if (_FLUIDPRIMMEM(np[l]) && spec<ncs){
    Pk=np[l].wk->Pkmem[spec];
  } else {
    Pk=_Pkmem(np,gl,l,spec);
  }
  return(Pk);
}


double _Nnmem(np_t np, gl_t *gl){
  double Nn;
  long spec; 
  Nn=0.0;
  for (spec=0; spec<ns; spec++){
    if (speciestype[spec]==SPECIES_NEUTRAL) { 
      Nn+=np.bs->U[spec]/_calM(spec)*calA;
    }
  }
  return(Nn);
}


double _Nn(np_t np, gl_t *gl){
  double Nn;
  if (_FLUIDPRIMMEM(np)){
    Nn=np.wk->Nnmem;
  } else {
    Nn=_Nnmem(np,gl);
  }
  return(Nn);
}


double _Nmem(np_t np, gl_t *gl){
  double N;
  long spec;
  
  N=0.0;
  for (spec=0; spec<ns; spec++){
    N+=np.bs->U[spec]/_calM(spec)*calA;
  }
  return(N);
}


double _N(np_t np, gl_t *gl){
  double N;
  if (_FLUIDPRIMMEM(np)){
    N=np.wk->Nmem;
  } else {
    N=_Nmem(np,gl);
  }
  return(N);
}


void find_dQbeam_dU(np_t np, gl_t *gl, flux_t dQbeamdU){
  long flux,spec;
  double dQbeamdN;
  flux_t dNdU;
  dQbeamdN=_dQbeam_dN(np,gl);
  for (flux=0; flux<nf; flux++) dNdU[flux]=0.0;
  for (spec=0; spec<ns; spec++) dNdU[spec]=1.0/_calM(spec)*calA;
  for (flux=0; flux<nf; flux++) dQbeamdU[flux]=dNdU[flux]*dQbeamdN;
}


static double _et_denom(double et, gl_t *gl){
  double ret;
  if (fabs(et)<gl->model.fluid.etdiv) {
    ret=gl->model.fluid.etdiv; 
  } else {
    ret=et;
  }
  return(ret);
}


/* TRUE if TEMODEL solves a transport equation for the energy of the bulk electrons */
bool is_TEMODEL_transport(gl_t *gl){
  long TEMODEL;
  bool TRANSPORT;
  TEMODEL=gl->model.fluid.TEMODEL;
  TRANSPORT=(TEMODEL!=TEMODEL_CONSTANT && TEMODEL!=TEMODEL_TEQUILIBRIUM && TEMODEL!=TEMODEL_LOCAL && TEMODEL!=TEMODEL_TVEQUILIBRIUM);
  return(TRANSPORT);
}


/* electron energy models (TEMODEL) of _Navier-Stokes_plasma and _Favre-Reynolds_plasma */

#define factTesource 1.0e0

/* TEMODELs deprecated since 26nov09a: TEMODELdeprecated[i] is given the value TEMODEL_DEPRECATED+i */
#define NUMTEMODELDEPRECATED 8
static char *TEMODELdeprecated[NUMTEMODELDEPRECATED]={"TEMODEL_TRANSPORT_PARENT2021","TEMODEL_TRANSPORTEMF",
  "TEMODEL_TRANSPORT_KIM2012","TEMODEL_TRANSPORT_RODRIGUEZ2024","TEMODEL_TRANSPORT_RODRIGUEZ2025",
  "TEMODEL_TRANSPORT_RODRIGUEZ2025_ADHOC","TEMODEL_TRANSPORT_PETERS2019","TEMODEL_TRANSPORT_RODRIGUEZ2026"};


void add_TEMODEL_constants_to_codex(SOAP_codex_t *codex){
  long cnt;
  SOAP_add_int_to_vars(codex,"TEMODEL_CONSTANT",TEMODEL_CONSTANT);
  SOAP_add_int_to_vars(codex,"TEMODEL_TEQUILIBRIUM",TEMODEL_TEQUILIBRIUM);
  SOAP_add_int_to_vars(codex,"TEMODEL_TVEQUILIBRIUM",TEMODEL_TVEQUILIBRIUM);
  SOAP_add_int_to_vars(codex,"TEMODEL_LOCAL",TEMODEL_LOCAL);
  SOAP_add_int_to_vars(codex,"TEMODEL_TRANSPORT_PARENT2024",TEMODEL_TRANSPORT_PARENT2024);
  SOAP_add_int_to_vars(codex,"TEMODEL_TRANSPORT_PARENT2027",TEMODEL_TRANSPORT_PARENT2027);
  /* deprecated constants: they remain defined so that the deprecation message is given */
  for (cnt=0; cnt<NUMTEMODELDEPRECATED; cnt++)
    SOAP_add_int_to_vars(codex,TEMODELdeprecated[cnt],TEMODEL_DEPRECATED+cnt);
}


/* reads TEMODEL and checks it; QEVMODEL must have been read before (read_model_fluid_vib()) */
void read_model_fluid_TEMODEL(SOAP_codex_t *codex){
  gl_t *gl=((readcontrolarg_t *)codex->action_args)->gl;
  find_int_var_from_codex(codex,"TEMODEL",&gl->model.fluid.TEMODEL);
  if (gl->model.fluid.TEMODEL>=TEMODEL_DEPRECATED && gl->model.fluid.TEMODEL<TEMODEL_DEPRECATED+NUMTEMODELDEPRECATED)
    fatal_error("%s is deprecated since 26nov09a. TEMODEL must be set to TEMODEL_CONSTANT, TEMODEL_TEQUILIBRIUM, TEMODEL_TVEQUILIBRIUM, TEMODEL_LOCAL, TEMODEL_TRANSPORT_PARENT2024 or TEMODEL_TRANSPORT_PARENT2027.",TEMODELdeprecated[gl->model.fluid.TEMODEL-TEMODEL_DEPRECATED]);
  if (gl->model.fluid.TEMODEL!=TEMODEL_CONSTANT && gl->model.fluid.TEMODEL!=TEMODEL_TEQUILIBRIUM && gl->model.fluid.TEMODEL!=TEMODEL_TVEQUILIBRIUM 
   && gl->model.fluid.TEMODEL!=TEMODEL_LOCAL && gl->model.fluid.TEMODEL!=TEMODEL_TRANSPORT_PARENT2024
   && gl->model.fluid.TEMODEL!=TEMODEL_TRANSPORT_PARENT2027)
    SOAP_fatal_error(codex,"TEMODEL must be set to TEMODEL_CONSTANT, TEMODEL_TEQUILIBRIUM, TEMODEL_TVEQUILIBRIUM, TEMODEL_LOCAL, TEMODEL_TRANSPORT_PARENT2024 or TEMODEL_TRANSPORT_PARENT2027.");
  if (gl->model.fluid.TEMODEL==TEMODEL_TVEQUILIBRIUM && _numvibspecies()==0)
    SOAP_fatal_error(codex,"TEMODEL_TVEQUILIBRIUM can not be used when no species has vibrationally excited states (VibSpecies();).");
}

/* Parent, Bernard, and Felipe Martin Rodriguez Fuentes. "Progress in electron energy modeling for plasma flows and discharges." Physics of Fluids 36.8 (2024). */
static void find_Qe_Parent2024(np_t *np, gl_t *gl, long l, double *Qe){
  spec_t N,rhok;
  double T,Te,Tref,Ntotal,lnLambda;
  long spec;
  Ntotal=0.0;
  for (spec=0; spec<ns; spec++){
    rhok[spec]=_rhok(np[l],spec);
    N[spec]=_rhok(np[l],spec)/_m(spec); 
    Ntotal+=N[spec];
  }
  T=_T(np[l],gl);
  Te=_Te(np[l]);
  Tref=300.0e0; //gas temperature at which the experiments or BOLSIG+ results of mueN and E/N were obtained
  lnLambda=_lnLambda(rhok, Te);
  *Qe=0.0;
  for (spec=0; spec<ns; spec++){
    if (speciestype[spec]==SPECIES_NEUTRAL){
      *Qe+=N[speceminus]*N[spec]*fabs(_C(speceminus))*_mueNk_from_Te(gl,spec,Te)*max(sqr(_EoverNk_from_Te(spec, Te))-3.0*kB*max(0.0,Te-Tref)/(_m(spec)*sqr(_mueNk_from_Te(gl,spec,Te))),0.0);
      *Qe+=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*_mueNk_from_Te(gl,spec,Te));
    }
    if (speciestype[spec]==SPECIES_IONPLUS || speciestype[spec]==SPECIES_IONMINUS){
//      *Qe+=rhok[speceminus]*rhok[spec]*(Te-T)*6.0*kB*sqr(_C(spec))*sqr(_C(speceminus))*lnLambda/(powint(pi*qe,3)*sqr(epsilon0*_m(speceminus)*_m(spec)));
      *Qe+=rhok[speceminus]*rhok[spec]*(pow(Te,-0.5)-T*pow(Te,-1.5))*pow(pi*_m(speceminus)/8.0/kB,1.5)*6.0*kB*sqr(_C(spec))*sqr(_C(speceminus))*lnLambda/(powint(pi,3)*sqr(epsilon0*_m(speceminus)*_m(spec)));
    }
  }
}


/* Parent, Bernard, and Brendan Perry. "Birth-Potential Multigroup Fluid Model for Ballistic Electrons: Breakdown and
   Cathode Sheath Regimes" (2027), Eq. (Qrelax). Same as TEMODEL_TRANSPORT_PARENT2024 except that the inelastic loss to each
   neutral species k is Ne*Nk*Lek(Te), with Lek the energy loss rate coefficient of _Lek_from_Te(), instead of being
   inferred from the swarm balance with E/N(Te) and mueN(Te); no reference temperature Tref is needed */
static void find_Qe_Parent2027(np_t *np, gl_t *gl, long l, double *Qe){
  spec_t N,rhok;
  double T,Te,lnLambda;
  long spec;
  for (spec=0; spec<ns; spec++){
    rhok[spec]=_rhok(np[l],spec);
    N[spec]=_rhok(np[l],spec)/_m(spec); 
  }
  T=_T(np[l],gl);
  Te=_Te(np[l]);
  lnLambda=_lnLambda(rhok, Te);
  *Qe=0.0;
  for (spec=0; spec<ns; spec++){
    if (speciestype[spec]==SPECIES_NEUTRAL){
      *Qe+=N[speceminus]*N[spec]*_Lek_from_Te(spec,Te);
      *Qe+=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*_mueNk_from_Te(gl,spec,Te));
    }
    if (speciestype[spec]==SPECIES_IONPLUS || speciestype[spec]==SPECIES_IONMINUS){
      *Qe+=rhok[speceminus]*rhok[spec]*(pow(Te,-0.5)-T*pow(Te,-1.5))*pow(pi*_m(speceminus)/8.0/kB,1.5)*6.0*kB*sqr(_C(spec))*sqr(_C(speceminus))*lnLambda/(powint(pi,3)*sqr(epsilon0*_m(speceminus)*_m(spec)));
    }
  }
}


void find_Qe(np_t *np, gl_t *gl, long l, double *Qe){
  switch (gl->model.fluid.TEMODEL){
    case TEMODEL_TRANSPORT_PARENT2024:
      find_Qe_Parent2024(np, gl, l, Qe);
    break;
    case TEMODEL_TRANSPORT_PARENT2027:
      find_Qe_Parent2027(np, gl, l, Qe);
    break;
    default:
      *Qe=0.0;
  }  
}


/* source terms to electron energy transport equation */
void find_Se(np_t *np, gl_t *gl, long l, flux_t S){
  long flux;
  double Qe,mue,Ne,Te,Tv,EdotJe;

  for (flux=0; flux<nf; flux++) S[flux]=0.0e0;

  Ne=_Nk(np[l],gl,speceminus);
  Te=_Te(np[l]);
  mue=_mu(np,gl,l,speceminus);

  switch (gl->model.fluid.TEMODEL){
    case TEMODEL_TRANSPORT_PARENT2024:
    case TEMODEL_TRANSPORT_PARENT2027:
      find_Qe(np, gl, l, &Qe);
      EdotJe=mue*Ne*_E_dot_Je_over_mueNe(np,gl,l);
#ifdef _AVERAGEDRATES_FLUID
      EdotJe=_averaged_rate(np[l],gl,"EDOTJE",EdotJe);
#endif
      //As derived in the document model/fluid/doc/Transport_Equations
      S[fluxee]=factTesource*(EdotJe-Qe);
    break;
    case TEMODEL_LOCAL:
      S[fluxee]=factTesource*_rhok(np[l],speceminus)*(_Te_local(np,gl,l,_T(np[l],gl))-Te);
    break;
    case TEMODEL_TEQUILIBRIUM:
      S[fluxee]=factTesource*_rhok(np[l],speceminus)*(_T(np[l],gl)-Te);
    break;
    case TEMODEL_TVEQUILIBRIUM:
      Tv=_smooth(np, gl, l, TYPELEVEL_FLUID, &(_Tv));
      S[fluxee]=factTesource*_rhok(np[l],speceminus)*(Tv-Te);
    break;
    case TEMODEL_CONSTANT:
      S[fluxee]=0.0;
    break;
    default:
      fatal_error("TEMODEL problem in find_Se().");
  }
}


static void find_dSe_dU_transport_Parent2024(np_t *np, gl_t *gl, long l, sqmat_t dSedU){
  long row,col,flux,spec;
  double k1,T,Te,Tref,dTe,Ntotal,lnLambda;
  double mueNk,EoverNk_plus_dTe,EoverNk,Te_pow_m05,Te_pow_m15,Te_pow_m25,fact[1];
  spec_t N,rhok;
  flux_t dTdU,dTedU;
  for (row=0; row<nf; row++) {
    for (col=0; col<nf; col++) {
      dSedU[row][col]=0.0e0;
    }
  }
  Ntotal=0.0;
  for (spec=0; spec<ns; spec++){
    rhok[spec]=_rhok(np[l],spec);
    N[spec]=_rhok(np[l],spec)/_m(spec); 
    Ntotal+=N[spec];
  }
  Te=_Te(np[l]);
  dTe=10.0;
  T=_T(np[l],gl);
  Tref=300.0e0;
  find_dT_dU(np[l], gl, dTdU);
  find_dTe_dU(np[l], gl, dTedU);
  lnLambda=_lnLambda(rhok, Te);
  Te_pow_m05=pow(Te,-0.5);
  Te_pow_m15=pow(Te,-1.5);
  Te_pow_m25=pow(Te,-2.5);
  for (spec=0; spec<ns; spec++){
    if (speciestype[spec]==SPECIES_NEUTRAL){
      mueNk=_mueNk_from_Te(gl,spec,Te);
      EoverNk_plus_dTe=_EoverNk_from_Te(spec, Te+dTe);
      EoverNk=_EoverNk_from_Te(spec, Te);
      //      *Qe+=N[speceminus]*N[spec]*fabs(_C(speceminus))*_mueNk_from_Te(gl,spec,Te)*max(sqr(_EoverNk_from_Te(spec, Te))-3.0*kB*max(0.0,Te-Tref)/(_m(spec)*sqr(_mueNk_from_Te(gl,spec,Te))),0.0);

      // wrt Te
      fact[0]=+(N[speceminus]*N[spec]*fabs(_C(speceminus))*mueNk*max(sqr(EoverNk_plus_dTe)-3.0*kB*max(0.0,Te-Tref)/(_m(spec)*sqr(mueNk)),0.0)
         -N[speceminus]*N[spec]*fabs(_C(speceminus))*mueNk*max(sqr(EoverNk)    -3.0*kB*max(0.0,Te-Tref)/(_m(spec)*sqr(mueNk)),0.0))/dTe;
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact[0]*dTedU[flux];
      // wrt rhoe
      dSedU[fluxee][speceminus]-=1.0/_m(speceminus)*fabs(_C(speceminus))*N[spec]*mueNk*max(sqr(EoverNk)-3.0*kB*max(0.0,Te-Tref)/(_m(spec)*sqr(mueNk)),0.0);
      // wrt N[spec]
      dSedU[fluxee][spec]-=N[speceminus]*fabs(_C(speceminus))*mueNk/_m(spec)*max(sqr(EoverNk)-3.0*kB*max(0.0,Te-Tref)/(_m(spec)*sqr(mueNk)),0.0);


//    *Qe+=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*_mueNk_from_Te(gl,spec,Te));
      // wrt T
      fact[0]=-3.0*kB*fabs(_C(speceminus))*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*mueNk);
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact[0]*dTdU[flux];
      // wrt Te
      fact[0]=3.0*kB*fabs(_C(speceminus))*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*mueNk);
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact[0]*dTedU[flux];
      // wrt rhoe
      dSedU[fluxee][speceminus]-=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*mueNk);
      // wrt rhok[spec]
      dSedU[fluxee][spec]-=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[speceminus]/(_m(speceminus)*sqr(_m(spec))*mueNk);
    }
    if (speciestype[spec]==SPECIES_IONPLUS || speciestype[spec]==SPECIES_IONMINUS){
      //*Qe+=rhok[speceminus]*rhok[spec]*(pow(Te,-0.5)-T*pow(Te,-1.5))*k1;
      k1=pow(pi*_m(speceminus)/8.0/kB,1.5)*6.0*kB*sqr(_C(spec))*sqr(_C(speceminus))*lnLambda/(powint(pi,3)*sqr(epsilon0*_m(speceminus)*_m(spec)));
      // wrt rhoe
      dSedU[fluxee][speceminus]-=rhok[spec]*(Te_pow_m05-T*Te_pow_m15)*k1;
      // wrt rhok[spec]
      dSedU[fluxee][spec]-=rhok[speceminus]*(Te_pow_m05-T*Te_pow_m15)*k1;
      // wrt T
      fact[0]=rhok[speceminus]*rhok[spec]*(-Te_pow_m15)*k1;
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact[0]*dTdU[flux];
      // wrt Te
      fact[0]=rhok[speceminus]*rhok[spec]*(-0.5*Te_pow_m15+1.5*T*Te_pow_m25)*k1;
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact[0]*dTedU[flux];
    }
  }
}


static void find_dSe_dU_transport_Parent2027(np_t *np, gl_t *gl, long l, sqmat_t dSedU){
  long row,col,flux,spec;
  double k1,T,Te,dTe,lnLambda;
  double mueNk,Lek,dLekdTe,Te_pow_m05,Te_pow_m15,Te_pow_m25,fact;
  spec_t N,rhok;
  flux_t dTdU,dTedU;
  for (row=0; row<nf; row++) {
    for (col=0; col<nf; col++) {
      dSedU[row][col]=0.0e0;
    }
  }
  for (spec=0; spec<ns; spec++){
    rhok[spec]=_rhok(np[l],spec);
    N[spec]=_rhok(np[l],spec)/_m(spec); 
  }
  Te=_Te(np[l]);
  dTe=10.0;
  T=_T(np[l],gl);
  find_dT_dU(np[l], gl, dTdU);
  find_dTe_dU(np[l], gl, dTedU);
  lnLambda=_lnLambda(rhok, Te);
  Te_pow_m05=pow(Te,-0.5);
  Te_pow_m15=pow(Te,-1.5);
  Te_pow_m25=pow(Te,-2.5);
  for (spec=0; spec<ns; spec++){
    if (speciestype[spec]==SPECIES_NEUTRAL){
      // *Qe+=N[speceminus]*N[spec]*_Lek_from_Te(spec,Te);
      Lek=_Lek_from_Te(spec,Te);
      dLekdTe=(_Lek_from_Te(spec,Te+dTe)-_Lek_from_Te(spec,max(Te-dTe,1.0)))/(Te+dTe-max(Te-dTe,1.0));
      // wrt Te
      fact=N[speceminus]*N[spec]*dLekdTe;
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact*dTedU[flux];
      // wrt rhoe
      dSedU[fluxee][speceminus]-=N[spec]*Lek/_m(speceminus);
      // wrt rhok[spec]
      dSedU[fluxee][spec]-=N[speceminus]*Lek/_m(spec);

      // *Qe+=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*_mueNk_from_Te(gl,spec,Te));
      mueNk=_mueNk_from_Te(gl,spec,Te);
      fact=3.0*kB*fabs(_C(speceminus))*rhok[speceminus]*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*mueNk);
      // wrt T and Te
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact*(dTedU[flux]-dTdU[flux]);
      // wrt rhoe
      dSedU[fluxee][speceminus]-=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[spec]/(_m(speceminus)*sqr(_m(spec))*mueNk);
      // wrt rhok[spec]
      dSedU[fluxee][spec]-=3.0*kB*fabs(_C(speceminus))*(Te-T)*rhok[speceminus]/(_m(speceminus)*sqr(_m(spec))*mueNk);
    }
    if (speciestype[spec]==SPECIES_IONPLUS || speciestype[spec]==SPECIES_IONMINUS){
      // *Qe+=rhok[speceminus]*rhok[spec]*(pow(Te,-0.5)-T*pow(Te,-1.5))*k1;
      k1=pow(pi*_m(speceminus)/8.0/kB,1.5)*6.0*kB*sqr(_C(spec))*sqr(_C(speceminus))*lnLambda/(powint(pi,3)*sqr(epsilon0*_m(speceminus)*_m(spec)));
      // wrt rhoe
      dSedU[fluxee][speceminus]-=rhok[spec]*(Te_pow_m05-T*Te_pow_m15)*k1;
      // wrt rhok[spec]
      dSedU[fluxee][spec]-=rhok[speceminus]*(Te_pow_m05-T*Te_pow_m15)*k1;
      // wrt T
      fact=rhok[speceminus]*rhok[spec]*(-Te_pow_m15)*k1;
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact*dTdU[flux];
      // wrt Te
      fact=rhok[speceminus]*rhok[spec]*(-0.5*Te_pow_m15+1.5*T*Te_pow_m25)*k1;
      for (flux=0; flux<nf; flux++) dSedU[fluxee][flux]-=fact*dTedU[flux];
    }
  }
}


void find_dSe_dU(np_t *np, gl_t *gl, long l, sqmat_t dSedU){
  long row,col;
  long flux;
  flux_t dTedU,dTdU,dTvdU;
  for (row=0; row<nf; row++) {
    for (col=0; col<nf; col++) {
      dSedU[row][col]=0.0e0;
    }
  }
  switch (gl->model.fluid.TEMODEL){
    case TEMODEL_TRANSPORT_PARENT2024:
      find_dSe_dU_transport_Parent2024(np,gl,l,dSedU);
    break;
    case TEMODEL_TRANSPORT_PARENT2027:
      find_dSe_dU_transport_Parent2027(np,gl,l,dSedU);
    break;
    case TEMODEL_LOCAL:
      //S[fluxee]=factTesource*_rhok(np[l],speceminus)*(_Te_local(np,gl,l,_T(np[l],gl))-_Te(np[l])); 
      /* wrt rhoe */
      dSedU[fluxee][speceminus]=factTesource*(_Te_local(np,gl,l,_T(np[l],gl))-_Te(np[l]));
      /* wrt to Te */
      find_dTe_dU(np[l], gl, dTedU);
      for (flux=0; flux<nf; flux++)
        dSedU[fluxee][flux]+=-factTesource*_rhok(np[l],speceminus)*dTedU[flux];
    break;
    case TEMODEL_TEQUILIBRIUM:
      //S[fluxee]=factTesource*_rhok(np[l],speceminus)*(_T(np[l],gl)-_Te(np[l])); 
      /* wrt rhoe */
      dSedU[fluxee][speceminus]=factTesource*(_T(np[l],gl)-_Te(np[l]));
      /* wrt to Te */
      find_dTe_dU(np[l], gl, dTedU);
      for (flux=0; flux<nf; flux++)
        dSedU[fluxee][flux]-=factTesource*_rhok(np[l],speceminus)*dTedU[flux];
      /* wrt to T */
      find_dT_dU(np[l], gl, dTdU);
      for (flux=0; flux<nf; flux++)
        dSedU[fluxee][flux]+=factTesource*_rhok(np[l],speceminus)*dTdU[flux];
    break;
    case TEMODEL_TVEQUILIBRIUM:
      //S[fluxee]=factTesource*_rhok(np[l],speceminus)*(_Tv(np[l],gl)-_Te(np[l])); 
      /* wrt rhoe */
      dSedU[fluxee][speceminus]=factTesource*(_Tv(np[l],gl)-_Te(np[l]));
      /* wrt to Te */
      find_dTe_dU(np[l], gl, dTedU);
      for (flux=0; flux<nf; flux++)
        dSedU[fluxee][flux]-=factTesource*_rhok(np[l],speceminus)*dTedU[flux];
      /* wrt to Tv */
      find_dTv_dU(np[l], gl, dTvdU);
      for (flux=0; flux<nf; flux++)
        dSedU[fluxee][flux]+=factTesource*_rhok(np[l],speceminus)*dTvdU[flux];
    break;
    case TEMODEL_CONSTANT:
      for (flux=0; flux<nf; flux++)
        dSedU[fluxee][flux]+=0.0;   
    break;
    default:
      fatal_error("TEMODEL can not be equal to %ld in find_dSe_dU().",gl->model.fluid.TEMODEL);
  }
}


/* sets U[fluxee] following TEMODEL once U has been updated in add_dUstar_to_U(); rhoe is the clipped
   electron density and eemem the electron specific energy before the update */
void update_U_ee_from_TEMODEL(np_t *np, gl_t *gl, long l, double rhoe, double eemem){
  switch (gl->model.fluid.TEMODEL){
    case TEMODEL_CONSTANT:
      np[l].bs->U[fluxee]=eemem*rhoe;
    break;
    case TEMODEL_TEQUILIBRIUM:
      np[l].bs->U[fluxee]=rhoe*_ee_from_Te(_T(np[l], gl));
    break;
    case TEMODEL_TVEQUILIBRIUM:
      np[l].bs->U[fluxee]=rhoe*_ee_from_Te(_Tv(np[l],gl));
    break;
    case TEMODEL_LOCAL:
      np[l].bs->U[fluxee]=rhoe*_ee_from_Te(_Te_local(np, gl, l,gl->model.fluid.Temin));
    break;
    case TEMODEL_TRANSPORT_PARENT2024:
    case TEMODEL_TRANSPORT_PARENT2027:
      /* the electron energy is transported: U[fluxee] is the one updated */
    break;
    default:
      fatal_error("Problem with TEMODEL=%ld in update_U_ee_from_TEMODEL().",gl->model.fluid.TEMODEL);
  }
}


/* in find_prim_fluid(), with TEMODEL_TEQUILIBRIUM and TEMODEL_LOCAL the electron temperature can not be less than T,
   and with TEMODEL_TVEQUILIBRIUM it can not be less than Tv; if so, ee, Te and U[fluxee] are set accordingly
   (rhoe is the electron density) and TRUE is returned */
bool clip_ee_from_TEMODEL(np_t np, gl_t *gl, double rhoe, double T, double Tv, double *ee, double *Te){
  bool CLIPPED;
  double Tmin;
  switch (gl->model.fluid.TEMODEL){
    case TEMODEL_TEQUILIBRIUM:
    case TEMODEL_LOCAL:
      Tmin=T;
      CLIPPED=TRUE;
    break;
    case TEMODEL_TVEQUILIBRIUM:
      Tmin=Tv;
      CLIPPED=TRUE;
    break;
    default:
      Tmin=0.0;
      CLIPPED=FALSE;
  }
  if (CLIPPED && *ee<_ee_from_Te(Tmin)) {
    *ee=_ee_from_Te(Tmin);
    np.bs->U[fluxee]=(*ee)*rhoe;
    *Te=_Te_from_ee(*ee);
  } else {
    CLIPPED=FALSE;
  }
  return(CLIPPED);
}


void find_Dstar(np_t *np, gl_t *gl, long l, long theta, metrics_t metricsint, flux_t Dstar) {
  double Vstar;
  double DeltaVrstar,sigma;
  long flux,r,row,k;
  //long i,m;
  long dim,spec;
  dim_t V;
  //dim_t dTedx,dTkdx;
  EXM_vec3D_t Vk,Ve,E,DeltaVr;
  double T,Te,etstar,Vkstar,Vestar,hk,Estar;
  spec_t mu;
  
  //find_metrics_at_node(np, gl, l, theta, &metricsint);
  for (row=0; row<nf; row++){
    Dstar[row]=0.0;
  }  
  for (dim=0; dim<nd; dim++){
    V[dim]=_V(np[l],dim);
  }
  find_E(np[l], gl, E);
  Estar=0.0;
  Vstar=0.0;
  for (dim=0; dim<nd; dim++) {
    Estar+=E[dim]*metricsint.X2[theta][dim];
    Vstar+=V[dim]*metricsint.X2[theta][dim];
  }
  T=_T(np[l],gl);
  Te=_Te(np[l]);
  etstar=_etstar(np[l]);
  sigma=_sigma_positive(np,gl,l);
  for (k=0; k<ns; k++) mu[k]=_mu(np,gl,l,k);

  for (r=0; r<ns; r++){
    find_DeltaVk(np, gl, l, r, DeltaVr);
    DeltaVrstar=0.0;
    for (dim=0; dim<nd; dim++) {
      DeltaVrstar+=DeltaVr[dim]*metricsint.X2[theta][dim];
    }
    Dstar[r]+=_betac(r)*DeltaVrstar;
    
    for (k=0; k<ns; k++){
      Dstar[k]+=1.0/_m(r)*_betaa(gl,k)*_C(r)*mu[k]*_betac(k)*_betac(r)*(DeltaVrstar+Vstar)/sigma*_rhok(np[l],r);
    }
  }

  for (k=0; k<ncs; k++){
    Dstar[k]+=(_s(k)-_betag(gl,k)+_betaa(gl,k))*mu[k]*Estar;
  }
#ifdef _CHEM_BALLISTIC
  add_Dstar_ballistic_groups(np, gl, l, metricsint, theta, Dstar);
#endif
  
  for (spec=0; spec<ns; spec++){
#ifdef _CHEM_BALLISTIC
    /* the ballistic groups carry directed kinetic energy, not enthalpy: they are left out of the enthalpy flux */
    if (_is_ballistic_group(spec)) continue;
#endif
    if (_Charge_number(spec)!=0){
      //find_Vk(np, gl, l, spec, Vk);
      if (spec==speceminus) {
        find_Ve_from_J(np, gl, l, Vk);
        //find_Ve_from_Je(np, gl, l, Vk);
      } else {
        find_Vk_from_Vk_at_interfaces(np, gl, l, spec, Vk);
      }
      
      //for (i=0; i<nd; i++){
      //  dTkdx[i]=0.0;
      //  for (m=0; m<nd; m++) {
      //    dTkdx[i]+=_dTkdXj(np,gl,l,m,spec)*_X(np[l],m,i)/2.0;
      //  }
      //}
      // get rid of the charged species thermal diffusion here, which we will add in Kstar matrix for stability
      //for (dim=0; dim<nd; dim++) Vk[dim]+=_mu(np,gl,l,spec)*kB/fabs(_C(spec))*dTkdx[dim];
    
      Vkstar=0.0e0;
      for (dim=0; dim<nd; dim++){
        Vkstar+=metricsint.X2[theta][dim]*Vk[dim];
      }
      if (spec==speceminus) hk=_hk_from_T_equilibrium(speceminus,Te); 
        else hk=_hk_from_T_equilibrium(spec,T);
      
      Dstar[fluxet]+=1.0/_et_denom(etstar,gl)*_betac(spec)*_w(np[l],spec)*hk*(Vkstar-Vstar);
    }
  }  

  if (is_TEMODEL_transport(gl)){
    //find_Vk(np, gl, l, speceminus, Ve);
    //find_Vk_from_Vk_at_interfaces(np, gl, l, speceminus, Ve);
    find_Ve_from_J(np, gl, l, Ve);
    //find_Ve_from_Je(np, gl, l, Ve);

    //for (i=0; i<nd; i++){
    //  dTedx[i]=0.0;
    //  for (m=0; m<nd; m++) {
    //    dTedx[i]+=_dTedXj(np,gl,l,m)*_X(np[l],m,i)/2.0;
    //  }
    //}
    // get rid of the electron thermal diffusion due to pressure gradients within electron velocity (we will add this in Kstar matrix for stability)
    //for (dim=0; dim<nd; dim++) Ve[dim]+=_mu(np,gl,l,speceminus)*kB/fabs(_C(speceminus))*dTedx[dim];


    Vestar=0.0e0;
    for (dim=0; dim<nd; dim++){
      Vestar+=metricsint.X2[theta][dim]*Ve[dim];
    }
    Dstar[fluxee]=5.0/3.0*(Vestar-Vstar); // check this later
  }

  if (is_node_bdry(np[l],TYPELEVEL_FLUID)){
#ifdef _CHEM_BALLISTIC
    /* at a boundary node, only the beam convection of the ballistic groups is kept: it carries the emission
       group from the cathode into the domain */
    for (flux=0; flux<nf; flux++) if (!_is_ballistic_group(flux)) Dstar[flux]=0.0;
    for (flux=0; flux<nf; flux++) Dstar[flux]*=metricsint.Omega/_Omega(np[l],gl);    
#else
    for (flux=0; flux<nf; flux++) Dstar[flux]=0.0;
#endif
  } else {
    for (flux=0; flux<nf; flux++) Dstar[flux]*=metricsint.Omega/_Omega(np[l],gl);    
  }
}


void find_Dstarplus(np_t *np, gl_t *gl, long l, long theta, metrics_t metricsint, flux_t Dstarplus) {
  flux_t Dstar;
  long dim, flux;
  double Xsum,astar,Vestar;

  //find_metrics_at_node(np, gl, l, theta, &metricsint);

  /*
  dim_t Ve;
  find_Ve_from_J(np, gl, l, Ve);
  Vestar=0.0e0;
  for (dim=0; dim<nd; dim++){
    Vestar+=metricsint.X2[theta][dim]*Ve[dim];
  }*/
  Vestar=0.0;

  /* find astar (for eigenvalue conditioning) */
  Xsum=0.0;
  for (dim=0; dim<nd; dim++) Xsum+=sqr(metricsint.X2[theta][dim]);
  Xsum=sqrt(Xsum);
  astar=_a(np[l],gl)*Xsum;

  /* first set Dstarplus to Dstar */
  find_Dstar(np, gl, l, theta, metricsint, Dstar);
  for (flux=0; flux<nf; flux++){
    Dstarplus[flux]=Dstar[flux];
  } 
 
  /* make all diagonal elements positive and condition the eigenvalues of the charged species*/
  for (flux=0; flux<nf; flux++){
    Dstarplus[flux]=0.5*(Dstar[flux]+fabs(Dstar[flux]));
    if (flux<ncs) Dstarplus[flux]=0.5*(Dstar[flux]+max(astar*gl->model.fluid.zetaD,fabs(Dstar[flux])));
    if (flux==fluxee) Dstarplus[flux]=0.5*(Dstar[flux]+max((astar+fabs(Vestar))*gl->model.fluid.zetaD,fabs(Dstar[flux])));
  }
  
}


void find_Dstarminus(np_t *np, gl_t *gl, long l, long theta, metrics_t metricsint, flux_t Dstarminus) {
  flux_t Dstar;
  long flux, dim;
  double Xsum,astar,Vestar;

  //find_metrics_at_node(np, gl, l, theta, &metricsint);

  /*
  dim_t Ve;
  find_Ve_from_J(np, gl, l, Ve);
  Vestar=0.0e0;
  for (dim=0; dim<nd; dim++){
    Vestar+=metricsint.X2[theta][dim]*Ve[dim];
  }*/
  Vestar=0.0;

 
  /* find astar (for eigenvalue conditioning) */
  Xsum=0.0;
  for (dim=0; dim<nd; dim++) Xsum+=sqr(metricsint.X2[theta][dim]);
  Xsum=sqrt(Xsum);
  astar=_a(np[l],gl)*Xsum;


  /* first set Dstarplus to Dstar */
  find_Dstar(np, gl, l, theta, metricsint, Dstar);
  for (flux=0; flux<nf; flux++){
    Dstarminus[flux]=Dstar[flux];
  } 

  /* make all diagonal elements negative */
  for (flux=0; flux<nf; flux++){
    Dstarminus[flux]=0.5*(Dstar[flux]-fabs(Dstar[flux]));
    if (flux<ncs) Dstarminus[flux]=0.5*(Dstar[flux]-max(astar*gl->model.fluid.zetaD,fabs(Dstar[flux])));
    if (flux==fluxee) Dstarminus[flux]=0.5*(Dstar[flux]-max((fabs(Vestar)+astar)*gl->model.fluid.zetaD,fabs(Dstar[flux])));
  }
}


double _DeltaVkstar(np_t *np, gl_t *gl, long l, long k, long theta){
  double ret;
  long dim;
  EXM_vec3D_t DeltaVk;
  find_DeltaVk(np, gl, l, k, DeltaVk);

  ret=0.0e0;
  for (dim=0; dim<nd; dim++){
    ret=ret+_X(np[l],theta,dim)*DeltaVk[dim];
  }
  return(ret);
}


double _DeltaVkstar_interface(np_t *np, gl_t *gl, long lL, long lR, long k, long theta, metrics_t metrics){
  double ret;
  long dim;
  EXM_vec3D_t DeltaVkL,DeltaVkR;
  find_DeltaVk(np, gl, lL, k, DeltaVkL);
  find_DeltaVk(np, gl, lR, k, DeltaVkR);

  ret=0.0e0;
  for (dim=0; dim<nd; dim++){
    ret=ret+metrics.X2[theta][dim]*minmod(DeltaVkL[dim],DeltaVkR[dim]);
  }
  return(ret);
}


void find_Dstarmat(np_t *np, gl_t *gl, long l, long theta, sqmat_t Dstar) {
  double Vstar;
  double DeltaVrstar,sigma;
  long r,row,col,k,i,m;
  long dim,spec;
  dim_t dTedx,dTdx;
  EXM_vec3D_t Vk,Ve,E;
  double T,Te,etstar,Vkstar,Vestar,hk,Estar;
  spec_t mu;
  
  for (row=0; row<nf; row++){
    for (col=0; col<nf; col++){
      Dstar[row][col]=0.0;
    }
  }  

  Vstar=_Vstar(np[l],theta);
  find_E(np[l], gl, E);
  Estar=0.0;
  for (dim=0; dim<nd; dim++) Estar+=E[dim]*_X(np[l],theta,dim);
  T=_T(np[l],gl);
  Te=_Te(np[l]);
  etstar=_etstar(np[l]);
  sigma=_sigma_positive(np,gl,l);
  for (k=0; k<ns; k++) mu[k]=_mu(np,gl,l,k);

  for (r=0; r<ns; r++){
    DeltaVrstar=_DeltaVkstar(np,gl,l,r,theta);
    Dstar[r][r]+=_betac(r)*DeltaVrstar;
    
    for (k=0; k<ns; k++){
      Dstar[k][k]+=1.0/_m(r)*_betaa(gl,k)*_C(r)*mu[k]*_betac(k)*_betac(r)*(DeltaVrstar+Vstar)/sigma*_rhok(np[l],r);
    }
  }

  for (k=0; k<ncs; k++){
    Dstar[k][k]+=(_s(k)-_betag(gl,k)+_betaa(gl,k))*_mu(np,gl,l,k)*Estar;
  }
#ifdef _CHEM_BALLISTIC
  add_Dstarmat_ballistic_groups(np, gl, l, theta, Dstar);
#endif
  
  for (i=0; i<nd; i++){
    dTedx[i]=0.0;
    for (m=0; m<nd; m++) {
      dTedx[i]+=_dTedXj(np,gl,l,m)*_X(np[l],m,i)/2.0;
    }
  }

  for (i=0; i<nd; i++){
    dTdx[i]=0.0;
    for (m=0; m<nd; m++) {
      dTdx[i]+=_dTkdXj(np,gl,l,m,ns-1)*_X(np[l],m,i)/2.0;
    }
  }
  
  
  for (spec=0; spec<ns; spec++){
#ifdef _CHEM_BALLISTIC
    /* the ballistic groups carry directed kinetic energy, not enthalpy: they are left out of the enthalpy flux */
    if (_is_ballistic_group(spec)) continue;
#endif
    if (_Charge_number(spec)!=0){
      //find_Vk(np, gl, l, spec, Vk);
      if (spec==speceminus) {
        find_Ve_from_J(np, gl, l, Vk);
        //find_Ve_from_Je(np, gl, l, Vk);
      } else {
        find_Vk_from_Vk_at_interfaces(np, gl, l, spec, Vk);
      }
      // get rid of the charged species thermal diffusion here, which we will add in Kstar matrix for stability
      for (dim=0; dim<nd; dim++) {
        if (spec==speceminus) Vk[dim]+=_mu(np,gl,l,spec)*kB/fabs(_C(spec))*dTedx[dim];
          else Vk[dim]+=_mu(np,gl,l,spec)*kB/fabs(_C(spec))*dTdx[dim];
      }
      Vkstar=0.0e0;
      for (dim=0; dim<nd; dim++){
        Vkstar+=_X(np[l],theta,dim)*Vk[dim];
      }
      if (spec==speceminus) hk=_hk_from_T_equilibrium(speceminus,Te); 
        else hk=_hk_from_T_equilibrium(spec,T);
      
      Dstar[fluxet][fluxet]+=1.0/_et_denom(etstar,gl)*_betac(spec)*_w(np[l],spec)*hk*(Vkstar-Vstar);


        
    }
  }  

  if (is_TEMODEL_transport(gl)){
    //find_Vk(np, gl, l, speceminus, Ve);
    //find_Vk_from_Vk_at_interfaces(np, gl, l, speceminus, Ve);
    find_Ve_from_J(np, gl, l, Ve);
    //find_Ve_from_Je(np, gl, l, Ve);

    // get rid of the electron thermal diffusion here, which we will add in Kstar matrix for stability
    for (dim=0; dim<nd; dim++) Ve[dim]+=_mu(np,gl,l,speceminus)*kB/fabs(_C(speceminus))*dTedx[dim];


    Vestar=0.0e0;
    for (dim=0; dim<nd; dim++){
      Vestar+=_X(np[l],theta,dim)*Ve[dim];
    }
    Dstar[fluxee][fluxee]=5.0/3.0*(Vestar-Vstar); // check this later
  }

  if (is_node_bdry(np[l],TYPELEVEL_FLUID)){
#ifdef _CHEM_BALLISTIC
    set_Dstarmat_to_zero_except_ballistic_groups(Dstar);
#else
    set_matrix_to_zero(Dstar);
#endif
  }
}


void find_Dstar_interface(np_t *np, gl_t *gl, long lL, long theta, flux_t Dstar) {
  double Vstar;
  double DeltaVrstar,sigma;
  long r,row,k,lR,i,m;
  long dim,spec,flux;
  EXM_vec3D_t Vk,Ve,VeR,VeL;
  dim_t dTedx;
  double T,Te,etstar,Vkstar,Vestar,hk,Estar;
  metrics_t metrics;
  
  for (row=0; row<nf; row++){
    Dstar[row]=0.0;
  }  

  lR=_al(gl,lL,theta,+1);
  find_metrics_at_interface(np, gl, lL, lR, theta, &metrics);
  Vstar=0.5*(_Vstar(np[lL],theta)+_Vstar(np[lR],theta));
  find_Estar_at_interface(np, gl, lL, lR, theta, &Estar);
  T=0.5*(_T(np[lL],gl)+_T(np[lR],gl));
  Te=0.5*(_Te(np[lL])+_Te(np[lR]));
  etstar=0.5*(_etstar(np[lL])+_etstar(np[lR]));
  sigma=0.5*(_sigma_positive(np,gl,lL)+_sigma_positive(np,gl,lR));

  for (r=0; r<ns; r++){
    DeltaVrstar=_DeltaVkstar_interface(np, gl, lL, lR, r, theta, metrics);
    Dstar[r]+=_betac(r)*DeltaVrstar;
    
    for (k=0; k<ns; k++){
      Dstar[k]+=1.0/_m(r)*_betaa(gl,k)*_C(r)*0.5*(_mu(np,gl,lL,k)+_mu(np,gl,lR,k))*_betac(k)*_betac(r)*(DeltaVrstar+Vstar)/sigma*0.5*(_rhok(np[lL],r)+_rhok(np[lR],r));
    }
  }

  for (k=0; k<ncs; k++){
    Dstar[k]+=(_s(k)-_betag(gl,k)+_betaa(gl,k))*0.5*(_mu(np,gl,lL,k)+_mu(np,gl,lR,k))*Estar;
  }
#ifdef _CHEM_BALLISTIC
  add_Dstar_interface_ballistic_groups(np, gl, lL, lR, metrics, theta, Dstar);
#endif
  
  for (spec=0; spec<ns; spec++){
#ifdef _CHEM_BALLISTIC
    /* the ballistic groups carry directed kinetic energy, not enthalpy: they are left out of the enthalpy flux */
    if (_is_ballistic_group(spec)) continue;
#endif
    if (_Charge_number(spec)!=0){
      find_Vk_at_interface(np, gl, lL, theta, spec, Vk);
      Vkstar=0.0e0;
      for (dim=0; dim<nd; dim++){
        Vkstar+=metrics.X2[theta][dim]*Vk[dim];
      }
      if (spec==speceminus) hk=_hk_from_T_equilibrium(speceminus,Te); 
        else hk=_hk_from_T_equilibrium(spec,T);
      Dstar[fluxet]+=1.0/_et_denom(etstar,gl)*_betac(spec)*0.5*(_w(np[lL],spec)+_w(np[lR],spec))*hk*(Vkstar-Vstar);
    }
  }  

  if (is_TEMODEL_transport(gl)){
    //find_Vk_at_interface(np, gl, lL, theta, speceminus, Ve);
    find_Ve_from_J(np, gl, lL, VeL);
    find_Ve_from_J(np, gl, lR, VeR);
    for (dim=0; dim<nd; dim++) Ve[dim]=minmod(VeL[dim],VeR[dim]); 
    for (i=0; i<nd; i++){
      dTedx[i]=0.0;
      for (m=0; m<nd; m++) {
        dTedx[i]+=_dTedXj_interface_upwind(np, gl, metrics, lL, theta, m)*metrics.X2[m][i];
      }
    }
    // get rid of the electron thermal diffusion here, which we will add in Kstar matrix for stability
    for (dim=0; dim<nd; dim++) Ve[dim]+=min(_mu(np,gl,lL,speceminus),_mu(np,gl,lR,speceminus))*kB/fabs(_C(speceminus))*dTedx[dim];

    Vestar=0.0e0;
    for (dim=0; dim<nd; dim++){
      Vestar+=metrics.X2[theta][dim]*Ve[dim];
    }
    Dstar[fluxee]=5.0/3.0*(Vestar-Vstar); // check this later
  }
  for (flux=0; flux<nf; flux++) Dstar[flux]*=metrics.Omega;

  if (is_node_bdry(np[lL],TYPELEVEL_FLUID) || is_node_bdry(np[lR],TYPELEVEL_FLUID)){
   // for (flux=0; flux<nf; flux++) Dstar[flux]=0.0;
  }
}



void find_Dstarmatplus(np_t *np, gl_t *gl, long l, long theta, sqmat_t Dstarplus) {
  sqmat_t Dstar;
  long row, col, dim;
  double Xsum,astar,Vestar;


  /* find astar (for eigenvalue conditioning) */
  Xsum=0.0;
  for (dim=0; dim<nd; dim++) Xsum+=sqr(_X(np[l],theta,dim));
  Xsum=sqrt(Xsum);
  astar=_a(np[l],gl)*Xsum;
/*  find_Ve_from_J(np, gl, l, Ve);
  Vestar=0.0e0;
  for (dim=0; dim<nd; dim++){
    Vestar+=_X(np[l],theta,dim)*Ve[dim];
  }
*/
  Vestar=0.0;



  /* first set Dstarplus to Dstar */
  find_Dstarmat(np, gl, l, theta, Dstar);
  for (row=0; row<nf; row++){
    for (col=0; col<nf; col++){
      Dstarplus[row][col]=Dstar[row][col];
    }
  } 
 
  /* make all diagonal elements positive and condition the eigenvalues of the charged species*/
  for (row=0; row<nf; row++){
    Dstarplus[row][row]=0.5*(Dstar[row][row]+fabs(Dstar[row][row]));
    if (row<ncs) Dstarplus[row][row]=0.5*(Dstar[row][row]+max(astar*gl->model.fluid.zetaD,fabs(Dstar[row][row])));
    if (row==fluxee) Dstarplus[row][row]=0.5*(Dstar[row][row]+max((astar+fabs(Vestar))*gl->model.fluid.zetaD,fabs(Dstar[row][row])));
    
  }
  
  /* fix negative species rows 
     Notes: - this would yield exactly the Steger-Warming scheme if only one type of negative species is present
            - when more than one type of negative species are present, this will still 
              result in Dstarplus+Dstarminus=Dstar*/
  for (row=0; row<ncs; row++){
    for (col=0; col<ncs; col++){
      if (col!=row)
        Dstarplus[row][col]=Dstar[row][col]/notzero(Dstar[col][col]-Dstar[row][row],1e-99)
                           *(Dstarplus[col][col]-Dstarplus[row][row]);
    }
  }


}


void find_Dstarmatminus(np_t *np, gl_t *gl, long l, long theta, sqmat_t Dstarminus) {
  sqmat_t Dstar;
  long row, col, dim;
  double Xsum,astar,Vestar;
  /*
  find_Ve_from_J(np, gl, l, Ve);
  Vestar=0.0e0;
  for (dim=0; dim<nd; dim++){
    Vestar+=_X(np[l],theta,dim)*Ve[dim];
  }*/
  Vestar=0.0;

 
  /* find astar (for eigenvalue conditioning) */
  Xsum=0.0;
  for (dim=0; dim<nd; dim++) Xsum+=sqr(_X(np[l],theta,dim));
  Xsum=sqrt(Xsum);
  astar=_a(np[l],gl)*Xsum;


  /* first set Dstarplus to Dstar */
  find_Dstarmat(np, gl, l, theta, Dstar);
  for (row=0; row<nf; row++){
    for (col=0; col<nf; col++){
      Dstarminus[row][col]=Dstar[row][col];
    }
  } 

  /* make all diagonal elements negative */
  for (row=0; row<nf; row++){
    Dstarminus[row][row]=0.5*(Dstar[row][row]-fabs(Dstar[row][row]));
    if (row<ncs) Dstarminus[row][row]=0.5*(Dstar[row][row]-max(astar*gl->model.fluid.zetaD,fabs(Dstar[row][row])));
    if (row==fluxee) Dstarminus[row][row]=0.5*(Dstar[row][row]-max((fabs(Vestar)+astar)*gl->model.fluid.zetaD,fabs(Dstar[row][row])));
  }
  
  /* fix negative species rows 
     Notes: - this would yield exactly the Steger-Warming scheme if only one type of negative species is present
            - when more than one type of negative species are present, this will still 
              result in Dstarplus+Dstarminus=Dstar*/
  for (row=0; row<ncs; row++){
    for (col=0; col<ncs; col++){
      if (col!=row)
        Dstarminus[row][col]=Dstar[row][col]/notzero(Dstar[col][col]-Dstar[row][row],1e-99)
                           *(Dstarminus[col][col]-Dstarminus[row][row]);
    }
  }


}


void find_H1(np_t *np, gl_t *gl, long l, flux_t H){
  long spec,flux;
  
  for (flux=0; flux<nf; flux++) {
    H[flux]=0.0;
  }

  for (spec=0; spec<ncs; spec++){
    
    H[spec]=_rhok(np[l],spec)*_mu(np,gl,l,spec);
  }
}


void find_H2(np_t *np, gl_t *gl, long l, flux_t H){
  double sigma_positive,mu;
  long spec,flux;
  for (flux=0; flux<nf; flux++) {
    H[flux]=0.0;
  }
  sigma_positive=_sigma_positive(np, gl, l);
  for (spec=0; spec<ncs; spec++){
    mu=_mu(np,gl,l,spec);
    H[spec]=_rhok(np[l],spec)*mu/sigma_positive;
  }
}


void find_dH1_dUstar(np_t *np, gl_t *gl, long l, sqmat_t dHdUstar){
  long row,col,spec;
  double Omega;
  spec_t mu;
#ifdef TEST
  spec_t rhok,dmukdrhok;
  flux_t dTkdU;
  long flux;
  double dmukdTk;
#endif

  for (row=0; row<nf; row++){
    for (col=0; col<nf; col++){
      dHdUstar[row][col]=0.0;
    }
  }	
  for (spec=0; spec<ns; spec++) {
    mu[spec]=_mu(np,gl,l,spec);
  }

  Omega=_Omega(np[l],gl);

//    H[spec]=rhok[spec]*mu[spec];

  /* wrt to rhok */
  for (spec=0; spec<ns; spec++){
      dHdUstar[spec][spec]+=1.0/Omega*mu[spec];
  }



#ifdef TEST
  /* wrt to muk */
  for (spec=0; spec<ns; spec++) {
    rhok[spec]=_rhok(np[l],spec);
  }
  for (spec=0; spec<ncs; spec++){
      if (spec==speceminus) find_dTe_dU(np[l], gl,  dTkdU); else find_dT_dU(np[l], gl, dTkdU);
      find_dmuk_from_rhok_Tk_Ek(gl, rhok, _Tk(np,gl,l,spec), _Ekmag(np,gl,l,spec), spec, &dmukdTk, dmukdrhok);
      for (flux=0; flux<nf; flux++) dHdUstar[spec][flux]+=1.0/Omega*rhok[spec]*(dmukdTk*dTkdU[flux]);
      for (flux=0; flux<ns; flux++) dHdUstar[spec][flux]+=1.0/Omega*rhok[spec]*(dmukdrhok[flux]);
  }
#endif
}


void find_dH2_dUstar(np_t *np, gl_t *gl, long l, sqmat_t dHdUstar){
  long row,col,spec;
  double Omega,sigma_positive;
  spec_t mu;
#ifdef TEST
  spec_t rhok,dmukdrhok;
  flux_t dTkdU,dsigmadU;
  flux_t dmukdU[ncs];
  long flux;
  double dmukdTk;
#endif

  for (row=0; row<nf; row++){
    for (col=0; col<nf; col++){
      dHdUstar[row][col]=0.0;
    }
  }	
  for (spec=0; spec<ns; spec++) {
    mu[spec]=_mu(np,gl,l,spec);
  }

  Omega=_Omega(np[l],gl);
  sigma_positive=_sigma_positive(np,gl,l);

//  H[spec]=rhok[spec]*mu[spec]/sigma_positive;
//  H[spec]=rhok[spec]*mu[spec]/notzero(sigma,1e-99);


  /* wrt to rhok */
  for (spec=0; spec<ns; spec++){
      dHdUstar[spec][spec]+=1.0/Omega*mu[spec]/sigma_positive;
  }



#ifdef TEST
  /* wrt to muk and to sigma=sum_c |C_c| N_c mu_c */
  for (spec=0; spec<ns; spec++) {
    rhok[spec]=_rhok(np[l],spec);
  }
  for (spec=0; spec<ncs; spec++){
    for (flux=0; flux<nf; flux++) dmukdU[spec][flux]=0.0;
    if (spec==speceminus) find_dTe_dU(np[l], gl,  dTkdU); else find_dT_dU(np[l], gl, dTkdU);
    find_dmuk_from_rhok_Tk_Ek(gl, rhok, _Tk(np,gl,l,spec), _Ekmag(np,gl,l,spec), spec, &dmukdTk, dmukdrhok);
    for (flux=0; flux<nf; flux++) dmukdU[spec][flux]+=dmukdTk*dTkdU[flux];
    for (flux=0; flux<ns; flux++) dmukdU[spec][flux]+=dmukdrhok[flux];
  }
  for (flux=0; flux<nf; flux++) dsigmadU[flux]=0.0;
  if (_sigma(np,gl,l)>gl->model.fluid.sigmadiv){
    for (spec=0; spec<ncs; spec++){
      dsigmadU[spec]+=fabs(_C(spec))*mu[spec]/_m(spec);
      for (flux=0; flux<nf; flux++) dsigmadU[flux]+=fabs(_C(spec))*rhok[spec]/_m(spec)*dmukdU[spec][flux];
    }
  }
  for (spec=0; spec<ncs; spec++){
    for (flux=0; flux<nf; flux++) 
      dHdUstar[spec][flux]+=1.0/Omega*rhok[spec]*(dmukdU[spec][flux]/sigma_positive-mu[spec]*dsigmadU[flux]/sqr(sigma_positive));
  }
#endif
}

#endif



/* ballistic electron model (parent2026), continued: source terms, boundary conditions and post variables */

#if defined(_CHEM_BALLISTIC) && defined(_FLUID_PLASMA)

/* the ambipolar form (betaa) of the drift flux mu_k rho_k J/sigma drops (mu_k rho_k/sigma) div(J), taking
   div(J)=-d(rhoc)/dt; but J excludes the ballistic groups, so that div(J)=-d(rhoc)/dt-div(Jb): the missing
   part is added to the source terms S of find_Semfield() */
void add_Semfield_ballistic_groups(np_t *np, gl_t *gl, long l, flux_t S){
  double divJb,sigma;
  long spec;
  divJb=_divJb(np,gl,l);
  sigma=_sigma_positive(np,gl,l);
  for (spec=0; spec<ns; spec++){
    S[spec]-=_betaa(gl,spec)*_mu(np,gl,l,spec)*_rhok(np[l],spec)/sigma*divJb;
  }
}


/* adds one contribution to an element of the source Jacobian; as in the chem module,
   only the negative contributions are kept unless TEST is defined */
static inline void add_to_dS_term(double *dS, double term){
#ifdef TEST
  *dS+=term;
#else
  *dS+=min(0.0,term);
#endif
}


/* energy source terms of the reactions of the ballistic electron model (parent2026), added to the source terms S of find_Schem(): the bulk
   electrons receive QB_BULKGAIN and lose QB_BULKLOSS (Eq. (64)); the kinetic energy of the ballistic groups is not part of
   the total energy, which hence receives what the groups lose in collisions and at the turning point (QB_GROUPLOSS) and
   loses what the electrons they receive from outside them bring (QB_GROUPGAIN) */
void add_Schem_ballistic(np_t *np, gl_t *gl, long l, spec_t rhok, double T, double Te, flux_t S){
  double Q[numQballistic],dQdT[numQballistic],dQdTe[numQballistic];
  spec_t dQdrhok[numQballistic];
  find_Q_ballistic(np[l], gl, rhok, T, Te, FALSE, Q, dQdrhok, dQdT, dQdTe);
  if (is_TEMODEL_transport(gl)) {
    S[fluxee]+=Q[QB_BULKGAIN]-Q[QB_BULKLOSS];
  }
  S[fluxet]+=Q[QB_GROUPLOSS]-Q[QB_GROUPGAIN];
}


/* Jacobian of the energy source terms of add_Schem_ballistic(), added to dS_dU of find_dSchem_dU(); QB_BULKGAIN and
   QB_GROUPLOSS are gains and QB_BULKLOSS and QB_GROUPGAIN are losses: each contribution goes through add_to_dS_term() */
void add_dSchem_dU_ballistic(np_t *np, gl_t *gl, long l, spec_t rhok, double T, double Te, flux_t dTdU, flux_t dTedU, sqmat_t dS_dU){
  long s,cnt,row,n;
  double sgn;
  double Q[numQballistic],dQdT[numQballistic],dQdTe[numQballistic];
  spec_t dQdrhok[numQballistic];
  find_Q_ballistic(np[l], gl, rhok, T, Te, TRUE, Q, dQdrhok, dQdT, dQdTe);
  for (cnt=0; cnt<4; cnt++){
    switch (cnt){
      case 0: row=fluxee; n=QB_BULKGAIN;  sgn=+1.0; break;
      case 1: row=fluxee; n=QB_BULKLOSS;  sgn=-1.0; break;
      case 2: row=fluxet; n=QB_GROUPLOSS; sgn=+1.0; break;
      default: row=fluxet; n=QB_GROUPGAIN; sgn=-1.0; break;
    }
    if (row==fluxee && !is_TEMODEL_transport(gl)) continue;
    for (s=0; s<ns; s++) add_to_dS_term(&(dS_dU[row][s]),sgn*dQdrhok[n][s]);
    for (s=0; s<nf; s++) add_to_dS_term(&(dS_dU[row][s]),sgn*dQdT[n]*dTdU[s]);
    for (s=0; s<nf; s++) add_to_dS_term(&(dS_dU[row][s]),sgn*dQdTe[n]*dTedU[s]);
  }
}


/* electron densities Nk at the cathode wall node lA, once those of the ions are set: with ballistic electrons, the
   secondary electrons of an electrode from which the lines of the ballistic electrons start all go to the emission group nb,
   whose flux normal to the wall is gamma times the ion flux to the wall (Eq. (70) of parent2026); the bulk and the volumetric
   groups receive nothing from the cathode (Eq. (71)); those of a dielectric wall or of a wall from which no line starts go
   to the bulk, as without ballistic electrons; gamma is the secondary emission coefficient of the wall */
void update_Nk_electrons_at_cathode_ballistic(np_t *np, gl_t *gl, long lA, long lB, long lC, long theta, long thetasgn, double gamma, spec_t Nk){
  double Gammai,Vemitn,linen,Newall,relaxNe_bdry;
  long dim,spec;
  dim_t n;

  relaxNe_bdry=gl->cycle.fluid.relaxNe_bdry;
  linen=0.0;
  if (gl->model.chem.BALLISTIC && !is_node_bdry_dielectric(np[lA])){
    if (!find_unit_vector_normal_to_boundary_plane(np, gl, lA, lB, lC, TYPELEVEL_FLUID_WORK, n))
      fatal_error("Problem finding the unit vector normal to the cathode in update_Nk_electrons_at_cathode_ballistic().");
    for (dim=0; dim<nd; dim++) linen+=np[lA].bs->ballisticline[dim]*n[dim];
  }
  if (linen<=1e-6){
    /* without ballistic electrons, or at a dielectric wall or a wall from which no line starts, the
       secondary electrons go to the bulk, whose drift flux is then gamma times the ion drift flux, as in the
       drift-diffusion model; the groups receive nothing */
    Newall=0.0;
    for (spec=0; spec<ncs; spec++){
      if (speciestype[spec]==SPECIES_IONPLUS) Newall+=_Nk(np[lB],gl,spec)*_mu(np,gl,lB,spec);
    }
    Newall*=gamma/_mu(np,gl,lB,speceminus);
    for (spec=0; spec<ns; spec++){
      if (speciestype[spec]==SPECIES_ELECTRON){
        if (spec==speceminus) Nk[spec]=_Nk(np[lA],gl,spec)+relaxNe_bdry*(Newall-_Nk(np[lA],gl,spec));
          else Nk[spec]=_Nk(np[lA],gl,spec)+relaxNe_bdry*(0.0-_Nk(np[lA],gl,spec));
      }
    }
  } else {
    Gammai=0.0;
    for (spec=0; spec<ncs; spec++){
      if (speciestype[spec]==SPECIES_IONPLUS) 
        Gammai+=Nk[spec]*max(0.0,_Vk_drift_perp_to_bdry(np, gl, lA, lB, lC, theta, thetasgn, spec));
    }
    Vemitn=_Ve_group(gl,specegroup(nb),_phi(np[lA],gl))*linen;
    if (Vemitn<=0.0) fatal_error("The emission group has no speed at the cathode: the potential there must be above phicathode-epsemit.");
    for (spec=0; spec<ns; spec++){
      if (speciestype[spec]==SPECIES_ELECTRON){
        if (spec==specegroup(nb)) Newall=gamma*Gammai/Vemitn; else Newall=0.0;
        Nk[spec]=_Nk(np[lA],gl,spec)+relaxNe_bdry*(Newall-_Nk(np[lA],gl,spec));
      }
    }
  }
}


/* bulk electron density Nk[speceminus] at the anode wall node lA of a wall that does not absorb the electrons: zero
   gradient (Eq. (72) of parent2026); with BALLISTIC=TRUE, the ballistic groups are then set by
   update_Nk_ballistic_groups_at_wall() */
void update_Nk_electrons_at_anode_ballistic(np_t *np, gl_t *gl, long lA, long lB, spec_t Nk){
  Nk[speceminus]=_Nk(np[lA],gl,speceminus)+gl->cycle.fluid.relaxNe_bdry*(_Nk(np[lB],gl,speceminus)-_Nk(np[lA],gl,speceminus));
}


/* densities Nk of the ballistic groups at the wall node lA of any wall, electrode or dielectric, once those of the ions
   are set; with BALLISTIC=TRUE, they follow the line t=np[lA].bs->ballisticline and not the cathode/anode test that sets the
   bulk electrons and the ions: where the line goes toward the wall or along it (t.n<=0, with n the unit vector normal
   to the wall pointing toward the fluid), the groups are upwinded and have a zero gradient; where the line leaves the
   wall (t.n>0), the groups flow in: at an electrode, the flux of the emission group normal to the wall is gamma
   times the ion flux to the wall (Eq. (70) of parent2026) and the other groups are relaxed to 0; at a dielectric wall,
   all groups are relaxed to 0; gamma is the secondary emission coefficient of the wall */
void update_Nk_ballistic_groups_at_wall(np_t *np, gl_t *gl, long lA, long lB, long lC, long theta, long thetasgn, double gamma, spec_t Nk){
  double Gammai,Vemitn,linen,Newall,relaxNe_bdry;
  long dim,spec;
  bool DIELECTRIC;
  dim_t n;

  if (!gl->model.chem.BALLISTIC) return;
  if (!find_unit_vector_normal_to_boundary_plane(np, gl, lA, lB, lC, TYPELEVEL_FLUID_WORK, n))
    fatal_error("Problem finding the unit vector normal to the wall in update_Nk_ballistic_groups_at_wall().");
  linen=0.0;
  for (dim=0; dim<nd; dim++) linen+=np[lA].bs->ballisticline[dim]*n[dim];

  if (linen<=1e-6){
    /* the line goes toward the wall or along it: upwinded, zero gradient */
    for (spec=0; spec<ns; spec++){
      if (_is_ballistic_group(spec)) Nk[spec]=_Nk(np[lB],gl,spec);
    }
  } else {
    /* the line leaves the wall: the groups flow in */
    relaxNe_bdry=gl->cycle.fluid.relaxNe_bdry;
    DIELECTRIC=is_node_bdry_dielectric(np[lA]);
    Gammai=0.0;
    Vemitn=0.0;
    if (!DIELECTRIC){
      for (spec=0; spec<ncs; spec++){
        if (speciestype[spec]==SPECIES_IONPLUS)
          Gammai+=Nk[spec]*max(0.0,_Vk_drift_perp_to_bdry(np, gl, lA, lB, lC, theta, thetasgn, spec));
      }
      Vemitn=_Ve_group(gl,specegroup(nb),_phi(np[lA],gl))*linen;
      if (Vemitn<=0.0) fatal_error("The emission group has no speed at the cathode: the potential there must be above phicathode-epsemit.");
    }
    for (spec=0; spec<ns; spec++){
      if (_is_ballistic_group(spec)){
        if (!DIELECTRIC && spec==specegroup(nb)) Newall=gamma*Gammai/Vemitn; else Newall=0.0;
        Nk[spec]=_Nk(np[lA],gl,spec)+relaxNe_bdry*(Newall-_Nk(np[lA],gl,spec));
      }
    }
  }
}


/* names of the numpostvarballistic post variables of the ballistic groups, varnum=0..numpostvarballistic-1: the kinetic
   energy in eV and the speed in m/s of each group, the total electron number density in 1/m3, the mean energy of all
   the electrons in eV, the current density in A/m2 of the ballistic groups along the line that they follow, and the
   components of the unit vector along this line */
void find_post_variable_name_ballistic(long varnum, char *varname){
  if (varnum>=0 && varnum<nb) sprintf(varname,"eps_e%ld",varnum+1);
  if (varnum>=nb && varnum<2*nb) sprintf(varname,"V_e%ld",varnum-nb+1);
  if (varnum==2*nb) sprintf(varname,"Ne_total");
  if (varnum==2*nb+1) sprintf(varname,"eps_mean");
  if (varnum==2*nb+2) sprintf(varname,"J_beam");
  if (varnum>=2*nb+3 && varnum<2*nb+3+nd) sprintf(varname,"ballisticline[%ld]",varnum-2*nb-3);
}


/* values of the post variables of find_post_variable_name_ballistic() at node l */
void find_post_variable_value_ballistic(np_t *np, long l, gl_t *gl, long varnum, double *varvalue){
  double phi,Ne,epssum,Jbeam;
  long spec;
  phi=_phi(np[l],gl);
  if (varnum>=0 && varnum<nb) *varvalue=_eps_group(gl,varnum+1,phi);
  if (varnum>=nb && varnum<2*nb) *varvalue=_Ve_group(gl,varnum-nb+1,phi);
  if (varnum>=2*nb){
    Ne=_Nk(np[l],gl,speceminus);
    epssum=_Nk(np[l],gl,speceminus)*1.5*kB*_Te(np[l])/echarge;
    Jbeam=0.0;
    for (spec=0; spec<ns; spec++){
      if (_is_ballistic_group(spec)){
        Ne+=_Nk(np[l],gl,spec);
        epssum+=_Nk(np[l],gl,spec)*_eps_group(gl,spec,phi);
        Jbeam+=_C(spec)*_Nk(np[l],gl,spec)*_Ve_group(gl,spec,phi);
      }
    }
    if (varnum==2*nb) *varvalue=Ne;
    if (varnum==2*nb+1) *varvalue=epssum/notzero(Ne,1e-99);
    if (varnum==2*nb+2) *varvalue=Jbeam;
    if (varnum>=2*nb+3 && varnum<2*nb+3+nd) *varvalue=np[l].bs->ballisticline[varnum-2*nb-3];
  }
}

#endif
