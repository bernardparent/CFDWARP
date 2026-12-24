// SPDX-License-Identifier: BSD-2-Clause
/*
Copyright 2025-2026 Felipe Martin Rodriguez Fuentes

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
This tool couples CFDWARP to Ansys FLUENT through a LINK LAYER: one layer of FLUENT cells (its own
cell zone) whose centres sit on the CFDWARP node plane that writes the interpolation file, and whose
whole state is driven to CFDWARP's by penalty sources.  FLUENT's first solved cells, just past the
link layer, sit on the CFDWARP node plane that reads FLUENT's answer.  The face between the two is
an ordinary interior face, so the flow may cross it in either direction.

inputs: a CFDWARP interpolation file (written by WriteInterpolationFileZone() on the link plane) and
        the list of FLUENT link-cell centres.
outputs: warp_output.dat, the CFDWARP state interpolated to those points; UDF.c, which installs it in
         the link layer (penalty sources) and on the outer face of the layer (profiles); and
         UDF_fluent2warp.c, which sends FLUENT's first solved cells back to CFDWARP.

The link needs FLUENT's DENSITY-BASED solver.
*/

#include "share.h"
#include <exm.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <unistd.h>
#include <limits.h>
#include <time.h>
#include <errno.h>
#include <stdarg.h>
#include <sys/stat.h>
#include <sys/types.h>

#define EOS 0
#define PROFILENAMELENGTH 256

/* ===========================================================================
   -exchange : the CFDWARP side of the CFDWARP <-> FLUENT rendezvous. The 
    CFDWARP control file reads, for example

       WriteInterpolationFileZone("w2f.int", ie-1,js, ie-1,je);
       system("./warp2fluent -exchange");
       ReadInterpolationFileZone("f2w.int", ie,js, ie,je);

    General steps:

     1. publish the binary payload CFDWARP just wrote, as xchg/w2f.<n>.int;
     2. interpolate it onto the FLUENT face centres -- the ordinary body of
        main() below -- producing warp_output.dat;
     3. stamp xchg/w2f.<n>.ready, wait for the peer's xchg/f2w.<n>.ready, and
        stage its payload under the fixed name f2w.int that Cycle() reads.

   All paths are relative to the current directory.
   =========================================================================== */
#define XDIR     "xchg"                     /* the exchange directory          */
#define XSTAGED  "f2w.int"                  /* the file Cycle() reads          */
#define XOUTPUT  "warp_output.dat"          /* the file UDF.c reads            */
#define XTIMEOUT 600.0                      /* s to wait for FLUENT            */
#define XPOLL    0.2                        /* s between two looks             */
static int    EXCHANGE=0;                   /* -exchange given                 */
static long   XSEQ=0;                       /* this exchange's number n        */
static int    XDONE=0;                      /* set once step 3 has succeeded   */
static int    XINTERVAL=20;                 /* -interval <n> -> WARP_INTERVAL  */
static char   FLSPEC[500]="";               /* -fluentspecies a,b=1e-6,...     */
static int    TRANSIENT=0;                  /* -transient given                */
static int    LINKZONE=-1;                  /* -linkzone: FLUENT link cell zone*/
static long   FLSPEC_NFL=0;                 /* FLUENT species in -fluentspecies*/
static char   UDSLIST[500]="";              /* -uds a,b,c                      */
static int    UDSGIVEN=0;                   /* -uds was given                  */
static int    PSIEPS=0;                     /* -psi epsilon                    */
/* two optional flags, both off by default.
     -ri <file>  CFDWARP read nodes (an interpolation file written on them): FLUENT
                 then sends its state AT those nodes, reconstructed with a gradient
     -relax a    under-relax the FLUENT answer staged as f2w.int
*/
static char   RIFILE[400]="";
static long   RN_N=0;
static double *RN_X=NULL;
static double RELAX=1.0;
/* The setup call records its -m file name here so that -exchange, which is
   called without -m, reads the same file (t=2022 post 220). */
#define XSETUP "warp2fluent.setup"

/* ---------------------------------------------------------------------------
   Variables beyond the default set (velocity, P, T, species), t=2022 post 161.
   Every variable of the -ii file, fluid ones first and then the EMField ones,
   gets a kind:
     XK_DEFAULT  V[i], P, T, w_*: exchanged as before
     XK_K        k   -> FLUENT's turbulent kinetic energy, C_K
     XK_PSI      psi -> FLUENT's specific dissipation rate C_O (KOMEGA models),
                        or its dissipation rate C_D with -psi epsilon
     XK_UDS      anything else (Tv, Te, phi, ...) -> FLUENT user-defined scalar
                 XUDS[], in the order of -uds, or in file order without it
   When FLUENT does not solve the counterpart (laminar, or fewer UDS), the
   generated UDF_fluent2warp.c sends instead: T for Tv and Te, since FLUENT's
   gas is then in thermal equilibrium; CFDWARP's own value across the link
   (zero gradient) for everything else; and, for the EMField variables when
   FLUENT carries none of them, no EMField section at all, which CFDWARP's
   zone read takes as "leave the EMField alone".  A file holding only the
   default set gives UDFs identical to the ones before this change.
   --------------------------------------------------------------------------- */
#define XK_DEFAULT 0
#define XK_K       1
#define XK_PSI     2
#define XK_UDS     3
#define XVAR_MAX   512
static long   XN=0;                         /* entries below: all variables    */
static long   XNFLUID=0;                    /* of which fluid                  */
static int    XKIND[XVAR_MAX];
static long   XUDS[XVAR_MAX];               /* FLUENT UDS index, -1 for none   */
static long   XNEXTRA=0;                    /* entries not XK_DEFAULT          */
static long   XNUDS=0;                      /* UDS slots used                  */

/* The sweep body of warp_collect_and_write(), as it appears in the generated
   UDF, serial (begin_c_loop) or parallel (begin_c_loop_int).  It collects
   FLUENT's FIRST SOLVED CELLS: every fluid cell outside the link zone that
   shares a face with a cell of the link zone.  That set is found from the mesh
   connectivity, so it needs no x station and no band, and it is the same set
   however the interface is curved or the cells are skewed.  The cell-side loop
   (rather than a loop over the seam faces) collects a cell once even if it
   touches the link layer through several faces.  begin_c_loop_int in parallel:
   the exterior cells of a partition are copies of another partition's interior
   ones and would be collected twice.  The neighbour across a partition boundary
   is an exterior cell, which is fine: only its thread ID is looked at.  These go
   through %s, so a %d in them is literal UDF text and is NOT doubled. */
static const char *SWEEP_CELLS =
  "  thread_loop_c(t, d) {\n"
  "    if (!FLUID_THREAD_P(t) || THREAD_ID(t) == WARP_LINK_ZONE) continue;\n"
  "    %s(c, t) {\n"
  "      if (warp_touches_link(c, t)) {\n"
  "        if (warp_nrec < WARP_MAXFACES) {\n"
  "          if (warp_fill_record(&warp_buf[warp_nrec*WARP_RECLEN], c, t)) warp_nrec++;\n"
  "          else warp_nbad++;\n"
  "        } else warp_nover++;\n"
  "      }\n"
  "    } %s(c, t)\n"
  "  }\n";
/* CFDWARP's own time and dt, out of the -ii header, kept for the clock check
   that -exchange -transient does against FLUENT's answer. */
static double XWARPTIME=0.0, XWARPDT=0.0;
/* The -ii nodes and their grid-line vectors, baked into UDF_fluent2warp.c so that
   the support of every record FLUENT sends back follows the CFDWARP grid where
   that record is (t=2022 post 163).  Per node: x[nd], dx1[nd], dx2[nd][, dx3[nd]]. */
static long   WSEED_N=0;
static int    MATCHED=0;                   /* every link-cell centre is a CFDWARP node */
static double *WSEED=NULL;
static int    XCLOCKOK=0;                   /* the two above have been read    */
static int warp_ieq(const char *a, const char *b) {
  while (*a && *b) {
    int ca=*a, cb=*b;
    if (ca>='A' && ca<='Z') ca += 'a'-'A';
    if (cb>='A' && cb<='Z') cb += 'a'-'A';
    if (ca!=cb) return 0;
    a++; b++;
  }
  return *a=='\0' && *b=='\0';
}

/* ===========================================================================
   Reading the FLUENT boundary point list given by -m.

   The list this tool interpolates to is one point per line and nd coordinates
   per point.  A mesh generator that also writes the FLUENT mesh can emit
   exactly that (make_mesh3d.py does), but the file FLUENT itself produces
   through File -> Export -> Solution Data, ASCII, is the same numbers with a
   header line, a leading cellnumber/nodenumber column, whatever scalars were
   asked for, and commas if the comma delimiter was chosen:

     cellnumber,    x-coordinate,    y-coordinate,    z-coordinate,   pressure
              1, 5.000000075E-02, 2.500000119E-04, 2.500000119E-04, 0.00000E+00

   Stripping that down by hand is both a chore and a silent trap: an extra
   column does not stop the old bare "%lf %lf %lf" loop, it shifts every point
   by one field and still parses, and the run that follows is wrong with no
   complaint anywhere.  So the layout is worked out here and reported.

   Accepted with no flag, in 2D and in 3D:
     - nd whitespace-separated numbers per line, no header      (as before)
     - a FLUENT ASCII export, space or comma delimited, with or without
       scalar columns after the coordinates
     - nd+1 columns with no header, the first taken as an index
   Anything else is refused, with a message saying what was found.

   Returns a freshly allocated flat array of nd*(*numpoints) doubles.
   =========================================================================== */
#define MESHLINELEN 8192
#define MESHMAXTOK  512

static int mesh_token_is_number(const char *s) {
  char *end;
  if (*s==EOS) return 0;
  strtod(s,&end);
  return (end!=s && *end==EOS);
}

/* Split in place on whitespace and commas.  Returns the number of fields found,
   which may exceed maxtok; only the first maxtok are stored. */
static long mesh_split(char *line, char **tok, long maxtok) {
  long n=0;
  char *p=line;
  while (*p!=EOS) {
    while (*p==' ' || *p=='\t' || *p=='\r' || *p=='\n' || *p==',' || *p==';') p++;
    if (*p==EOS) break;
    if (n<maxtok) tok[n]=p;
    n++;
    while (*p!=EOS && *p!=' ' && *p!='\t' && *p!='\r' && *p!='\n' && *p!=',' && *p!=';') p++;
    if (*p!=EOS) { *p=EOS; p++; }
  }
  return n;
}

static double *read_fluent_bdry_mesh(const char *filename, long nd, long *numpoints) {
  FILE *fp;
  char line[MESHLINELEN], namecopy[MESHLINELEN];
  char *tok[MESHMAXTOK], *nametok[MESHMAXTOK];
  const char *coordname[3]={"x-coordinate","y-coordinate","z-coordinate"};
  const char *shortname[3]={"x","y","z"};
  long ntok,nname,ncol=0,nline=0,nheader=0,npt=0,cap=0,dim,l,nignored;
  long ccol[3],idxcol=-1;
  int LAYOUTSET=0,NAMESFOUND=0,NODEEXPORT=0,INDEXWARNED=0,COMMAS=0,ALLNUM;
  double *x=NULL,idx,previdx=0.0;

  for (dim=0; dim<3; dim++) ccol[dim]=-1;
  fp=fopen(filename,"r");
  if (!fp) {
    fprintf(stderr,"\n\nCould not open FLUENT mesh file %s\n\n",filename);
    exit (EXIT_FAILURE);
  }
  while (fgets(line,MESHLINELEN,fp)!=NULL) {
    nline++;
    if (strchr(line,'\n')==NULL && !feof(fp)) {
      fprintf(stderr,"\n\nLine %ld of %s is longer than %d characters.\n\n",
              nline,filename,MESHLINELEN-1);
      exit (EXIT_FAILURE);
    }
    if (strchr(line,',')!=NULL) COMMAS=1;
    snprintf(namecopy,sizeof(namecopy),"%s",line);
    ntok=mesh_split(line,tok,MESHMAXTOK);
    if (ntok==0) continue;                    /* blank line */
    if (ntok>MESHMAXTOK) {
      fprintf(stderr,"\n\nLine %ld of %s has %ld fields, more than the %d this reader holds.\n\n",
              nline,filename,ntok,MESHMAXTOK);
      exit (EXIT_FAILURE);
    }
    ALLNUM=1;
    for (l=0; l<ntok; l++) if (!mesh_token_is_number(tok[l])) ALLNUM=0;
    if (!ALLNUM) {
      if (npt>0) {
        fprintf(stderr,"\n\nLine %ld of %s is not a row of numbers but %ld points have already\n"
                       "been read. A second header partway down is what several exported surfaces\n"
                       "concatenated into one file look like; export the interface zone alone.\n\n",
                nline,filename,npt);
        exit (EXIT_FAILURE);
      }
      nheader++;
      nname=mesh_split(namecopy,nametok,MESHMAXTOK);
      if (nname>MESHMAXTOK) nname=MESHMAXTOK;
      for (l=0; l<nname; l++) {
        for (dim=0; dim<nd && dim<3; dim++)
          if (warp_ieq(nametok[l],coordname[dim]) || warp_ieq(nametok[l],shortname[dim])) ccol[dim]=l;
        if (l==0 && warp_ieq(nametok[l],"nodenumber")) NODEEXPORT=1;
      }
      NAMESFOUND=1;
      for (dim=0; dim<nd; dim++) if (ccol[dim]<0) NAMESFOUND=0;
      continue;
    }
    /* a data line */
    if (!LAYOUTSET) {
      ncol=ntok;
      if (NAMESFOUND) {
        /* the header named them; keep those columns */
      } else if (ntok==nd) {
        for (dim=0; dim<nd; dim++) ccol[dim]=dim;
      } else if (ntok==nd+1) {
        for (dim=0; dim<nd; dim++) ccol[dim]=dim+1;
      } else {
        fprintf(stderr,"\n\nLine %ld of %s is the first row of data and has %ld columns, the\n"
                       "CFDWARP interpolation file is %ldD, and no header names the coordinate\n"
                       "columns, so which columns hold the coordinates cannot be told. Export it\n"
                       "from FLUENT with its header, or strip it to %ld coordinates per line.\n\n",
                nline,filename,ntok,nd,nd);
        exit (EXIT_FAILURE);
      }
      for (dim=0; dim<nd; dim++) if (ccol[dim]<0 || ccol[dim]>=ncol) {
        fprintf(stderr,"\n\nColumn %ld was asked for as the %s coordinate of %s but its rows hold\n"
                       "only %ld columns.\n\n",ccol[dim]+1,shortname[dim],filename,ncol);
        exit (EXIT_FAILURE);
      }
      idxcol = (ccol[0]>0 ? 0 : -1);
      LAYOUTSET=1;
    }
    if (ntok!=ncol) {
      fprintf(stderr,"\n\nLine %ld of %s has %ld columns and the first row of data had %ld.\n\n",
              nline,filename,ntok,ncol);
      exit (EXIT_FAILURE);
    }
    if (npt==cap) {
      cap = (cap==0 ? 4096 : 2*cap);
      x = (double *)realloc(x,(size_t)cap*(size_t)nd*sizeof(double));
      if (!x) {
        fprintf(stderr,"\n\nOut of memory reading %s at point %ld.\n\n",filename,npt);
        exit (EXIT_FAILURE);
      }
    }
    for (dim=0; dim<nd; dim++) x[npt*nd+dim]=strtod(tok[ccol[dim]],NULL);
    if (idxcol>=0) {
      idx=strtod(tok[idxcol],NULL);
      if (npt>0 && idx<=previdx && !INDEXWARNED) {
        fprintf(stdout,"\n  WARNING the index column of %s restarts at line %ld. That is what\n"
                       "          several exported surfaces in one file look like; this tool\n"
                       "          cannot tell them apart and interpolates to every point in the\n"
                       "          file. Export the interface zone alone.\n",filename,nline);
        INDEXWARNED=1;
      }
      previdx=idx;
    }
    npt++;
  }
  fclose(fp);
  if (npt==0) {
    fprintf(stderr,"\n\nNo point was read from %s: %ld line%s, %ld of them header or text.\n\n",
            filename,nline,nline==1?"":"s",nheader);
    exit (EXIT_FAILURE);
  }
  nignored = ncol - nd - (idxcol>=0 ? 1 : 0);
  fprintf(stdout,"\n  %s: %ld column%s%s, %ld header line%s;",
          filename,ncol,ncol==1?"":"s",COMMAS?", comma delimited":"",
          nheader,nheader==1?"":"s");
  if (nd==3) fprintf(stdout," coordinates from columns %ld,%ld,%ld",ccol[0]+1,ccol[1]+1,ccol[2]+1);
  else       fprintf(stdout," coordinates from columns %ld,%ld",ccol[0]+1,ccol[1]+1);
  if (NAMESFOUND) fprintf(stdout," (named in the header)");
  if (idxcol>=0) fprintf(stdout,", column 1 an index");
  if (nignored>0) fprintf(stdout,", %ld column%s ignored",nignored,nignored==1?"":"s");
  fprintf(stdout,"\n");
  if (NODEEXPORT)
    fprintf(stdout,"  WARNING the header of %s says nodenumber, so these are FLUENT MESH NODES,\n"
                   "          not face centres. The generated UDF gives each FLUENT face the row\n"
                   "          NEAREST its centroid, so a node list offsets the profile by half a\n"
                   "          cell and leaves the surplus rows unused. Re-export with Location\n"
                   "          set to Cell-Centered -- in the TUI the last answer to\n"
                   "            /file/export/ascii out.txt <zone> () no pressure () yes\n"
                   "          is that setting, and it needs the case initialized first.\n",filename);
  *numpoints=npt;
  return x;
}

/* -fluentspecies, parsed once by parse_fluentspecies().  An entry is either a
   FLUENT species name, in the order the FLUENT mixture material lists them (bulk
   species last), or name=value for a CFDWARP species that FLUENT does not carry
   at all, which is then sent to CFDWARP at that fixed mass fraction.  The FLUENT
   index of a species is its position among the entries WITHOUT a value. */
#define FLSPEC_MAX 64
static long   FLS_N=0;
static char   FLS_NAME[FLSPEC_MAX][128];
static int    FLS_FIXED[FLSPEC_MAX];
static double FLS_VAL[FLSPEC_MAX];

static void parse_fluentspecies(void) {
  const char *s=FLSPEC;
  char item[128], *eq, *end;
  long n;
  FLS_N=0; FLSPEC_NFL=0;
  while (*s) {
    n=0;
    while (*s==' ' || *s=='\t') s++;
    while (*s && *s!=',' && n<(long)sizeof(item)-1) item[n++]=*s++;
    while (n>0 && (item[n-1]==' ' || item[n-1]=='\t')) n--;
    item[n]='\0';
    while (*s && *s!=',') s++;
    if (*s==',') s++;
    if (n==0) continue;
    if (FLS_N>=FLSPEC_MAX) {
      fprintf(stderr,"\n\n-fluentspecies holds more than %d entries\n\n",FLSPEC_MAX);
      exit (EXIT_FAILURE);
    }
    FLS_FIXED[FLS_N]=0; FLS_VAL[FLS_N]=0.0;
    eq=strchr(item,'=');
    if (eq!=NULL) {
      *eq='\0';
      FLS_VAL[FLS_N]=strtod(eq+1,&end);
      if (end==eq+1 || *end!='\0' || !(FLS_VAL[FLS_N]>0.0) || !(FLS_VAL[FLS_N]<1.0)) {
        fprintf(stderr,"\n\n-fluentspecies: the fixed mass fraction of %s must be a number between\n"
                       "0 and 1, both excluded, got \"%s\"\n\n",item,eq+1);
        exit (EXIT_FAILURE);
      }
      FLS_FIXED[FLS_N]=1;
    } else FLSPEC_NFL++;
    snprintf(FLS_NAME[FLS_N],sizeof(FLS_NAME[FLS_N]),"%s",item);
    FLS_N++;
  }
}

/* Entry of -fluentspecies naming a CFDWARP species, or -1 */
static long fluent_species_entry(const char *warpname) {
  const char *p=warpname;
  long l;
  if (strncmp(p,"w_",2)==0) p += 2;
  for (l=0; l<FLS_N; l++) if (warp_ieq(FLS_NAME[l],p)) return l;
  return -1;
}

/* FLUENT index of a CFDWARP species, -1 if -fluentspecies does not list it as a
   FLUENT species (absent, or given a fixed value) */
static long fluent_species_index(const char *warpname, char *flname, long flsize) {
  long l, e, idx=0;
  if (flname && flsize>0) flname[0]='\0';
  e=fluent_species_entry(warpname);
  if (e<0 || FLS_FIXED[e]) return -1;
  for (l=0; l<e; l++) if (!FLS_FIXED[l]) idx++;
  if (flname && flsize>0) snprintf(flname,(size_t)flsize,"%s",FLS_NAME[e]);
  return idx;
}

/* the default set: velocity (either spelling), P, T and the species */
static int is_default_var(const char *s) {
  return strcmp(s,"V[0]")==0 || strcmp(s,"V[1]")==0 || strcmp(s,"V[2]")==0
      || strcmp(s,"V_X")==0  || strcmp(s,"V_Y")==0  || strcmp(s,"V_Z")==0
      || strcmp(s,"P")==0    || strcmp(s,"T")==0    || strncmp(s,"w_",2)==0;
}

/* Fills XKIND and XUDS for names[0..nall-1], the fluid variables (nfluid of
   them) followed by the EMField ones.  See XK_DEFAULT above. */
static void classify_extra_vars(char **names, long nfluid, long nall) {
  long i, n, u;
  char item[128];
  const char *s;
  if (nall>XVAR_MAX) {
    fprintf(stderr,"\n\nThe -ii file holds %ld variables, more than the %d this tool takes.\n\n",nall,XVAR_MAX);
    exit (EXIT_FAILURE);
  }
  XN=nall; XNFLUID=nfluid; XNEXTRA=0; XNUDS=0;
  for (i=0; i<nall; i++) {
    XUDS[i]=-1;
    if (i<nfluid && is_default_var(names[i])) XKIND[i]=XK_DEFAULT;
    else if (i<nfluid && strcmp(names[i],"k")==0) XKIND[i]=XK_K;
    else if (i<nfluid && strcmp(names[i],"psi")==0) XKIND[i]=XK_PSI;
    else XKIND[i]=XK_UDS;
    if (XKIND[i]!=XK_DEFAULT) XNEXTRA++;
  }
  if (!UDSGIVEN) {
    /* every XK_UDS variable, in file order */
    for (i=0; i<nall; i++) if (XKIND[i]==XK_UDS) XUDS[i]=XNUDS++;
    return;
  }
  if (strcmp(UDSLIST,"none")==0) return;
  s=UDSLIST; u=0;
  while (*s) {
    n=0;
    while (*s && *s!=',' && n<(long)sizeof(item)-1) item[n++]=*s++;
    item[n]='\0';
    while (*s && *s!=',') s++;
    if (*s==',') s++;
    if (n==0) continue;
    for (i=0; i<nall; i++) if (strcmp(names[i],item)==0) break;
    if (i==nall) {
      fprintf(stderr,"\n\n-uds names %s, which is not a variable of the -ii file.\n\n",item);
      exit (EXIT_FAILURE);
    }
    if (XKIND[i]!=XK_UDS) {
      fprintf(stderr,"\n\n-uds names %s, which %s.\n\n",item,
              XKIND[i]==XK_DEFAULT ? "FLUENT solves itself"
                                   : "goes to FLUENT's turbulence model, not to a UDS");
      exit (EXIT_FAILURE);
    }
    if (XUDS[i]>=0) {
      fprintf(stderr,"\n\n-uds names %s twice.\n\n",item);
      exit (EXIT_FAILURE);
    }
    XUDS[i]=u++;
  }
  XNUDS=u;
}

/* Append one line to xchg/warp_exchange.log, the running record of the coupling */
static void xlog(const char *fmt, ...) {
  char name[440];
  va_list ap;
  FILE *fp;
  snprintf(name,sizeof(name),"%s/warp_exchange.log",XDIR);
  fp=fopen(name,"a");
  if (fp==NULL) return;
  fprintf(fp,"exchange %ld: ",XSEQ);
  va_start(ap,fmt);
  vfprintf(fp,fmt,ap);
  va_end(ap);
  fprintf(fp,"\n");
  fclose(fp);
}

static int xexists(const char *path) {
  return (access(path,F_OK)==0);
}

/* Remove the file the control file is about to read, so that a failed exchange
   stops CFDWARP with a message instead of letting it march on stale data. */
static void xchg_atexit(void) {
  if (!EXCHANGE || XDONE) return;
  if (unlink(XSTAGED)==0 || errno==ENOENT)
    xlog("failed before the peer answered; %s removed so that the read which "
         "follows stops CFDWARP",XSTAGED);
  else
    xlog("failed before the peer answered, and %s could not be removed: %s. "
         "CFDWARP will read stale data",XSTAGED,strerror(errno));
}

static void xchg_begin(char *input, size_t insize) {
  char name[440], dst[400];
  FILE *fp;
  struct stat st;

  if (stat(XDIR,&st)!=0 || !S_ISDIR(st.st_mode)) {
    fprintf(stderr,"\nwarp2fluent -exchange: the exchange directory %s does not exist in the\n"
                   "working directory %s. Create it, and empty it, before the run: the\n"
                   "rendezvous keeps every message it has ever sent, so a stale xchg/ makes\n"
                   "this process answer exchange 0 with the previous run's reply.\n",
            XDIR,getcwd(name,sizeof(name))?name:"?");
    exit (EXIT_FAILURE);
  }
  snprintf(name,sizeof(name),"%s/seq",XDIR);
  fp=fopen(name,"r");
  if (fp!=NULL) {
    if (fscanf(fp,"%ld",&XSEQ)!=1) XSEQ=0;
    fclose(fp);
  }
  snprintf(name,sizeof(name),"%s/w2f.%ld.ready",XDIR,XSEQ);
  if (xexists(name)) {
    fprintf(stderr,"\nwarp2fluent -exchange: %s is already there, and exchange %ld is the one\n"
                   "about to be published. The rendezvous never deletes anything, so %s holds\n"
                   "messages from an earlier attempt: the FLUENT side will answer that stale\n"
                   "request instead of waiting for this one. Empty %s and restart both codes.\n"
                   "Removing %s/seq on its own does not do it -- it only renumbers this side\n"
                   "back onto messages that are still lying there.\n",
            name,XSEQ,XDIR,XDIR,XDIR);
    xlog("refused to start: %s is a leftover from an earlier run",name);
    exit (EXIT_FAILURE);
  }
  snprintf(name,sizeof(name),"%s/f2w.%ld.ready",XDIR,XSEQ);
  if (xexists(name)) {
    fprintf(stderr,"\nwarp2fluent -exchange: %s is already there before exchange %ld has been\n"
                   "asked. A reply cannot precede its request, so %s holds messages from an\n"
                   "earlier attempt and this exchange would return the previous run's answer\n"
                   "at once. Empty %s and restart both codes.\n",
            name,XSEQ,XDIR,XDIR);
    xlog("refused to start: %s is a leftover from an earlier run",name);
    exit (EXIT_FAILURE);
  }
  if (!xexists(input)) {
    fprintf(stderr,"\nwarp2fluent -exchange: %s is not in the working directory. That file is\n"
                   "written by the WriteInterpolationFile() call which must come immediately\n"
                   "before this system() call in Cycle(), and its name must match -ii.\n",input);
    exit (EXIT_FAILURE);
  }
  if (snprintf(dst,sizeof(dst),"%s/w2f.%ld.int",XDIR,XSEQ)>=(int)sizeof(dst) || insize<sizeof(dst)) {
    fprintf(stderr,"\nwarp2fluent -exchange: the exchange directory name %s is too long\n",XDIR);
    exit (EXIT_FAILURE);
  }
  if (rename(input,dst)!=0) {
    fprintf(stderr,"\nwarp2fluent -exchange: could not publish %s as %s: %s\n",
            input,dst,strerror(errno));
    exit (EXIT_FAILURE);
  }
  snprintf(input,insize,"%s",dst);

  snprintf(name,sizeof(name),"%s/warp2fluent.%ld.log",XDIR,XSEQ);
  if (freopen(name,"w",stdout)==NULL)
    fprintf(stderr,"warp2fluent -exchange: could not open %s, leaving stdout alone\n",name);
}

/* Step 3.  Everything below runs after warp_output.dat is on disk. */
static void relax_staged(void);
static void xchg_finish(void) {
  char tmp[460], stamp[460], want[460], payload[460], err[460], stop[460], seqf[460];
  char buf[8192];
  FILE *fp, *in, *out;
  size_t nread;
  double waited=0.0;
  struct timespec ts;
  int c;

  snprintf(err ,sizeof(err ),"%s/ERROR",XDIR);
  snprintf(stop,sizeof(stop),"%s/STOP" ,XDIR);
  snprintf(want,sizeof(want),"%s/f2w.%ld.ready",XDIR,XSEQ);

  snprintf(tmp  ,sizeof(tmp  ),"%s/.stamp.%ld",XDIR,(long)getpid());
  snprintf(stamp,sizeof(stamp),"%s/w2f.%ld.ready",XDIR,XSEQ);
  fp=fopen(tmp,"w");
  if (fp==NULL || fclose(fp)!=0 || rename(tmp,stamp)!=0) {
    fprintf(stderr,"\nwarp2fluent -exchange: could not publish the stamp %s: %s\n",
            stamp,strerror(errno));
    xlog("could not publish the stamp %s: %s",stamp,strerror(errno));
    return;                     /* atexit removes the staged file */
  }

  ts.tv_sec =(time_t)XPOLL;
  ts.tv_nsec=(long)((XPOLL-(double)ts.tv_sec)*1.0e9);
  while (!xexists(want)) {
    if (xexists(err)) {
      /* The FLUENT side found data it refuses to send. It publishes the reason
         and no payload */
      fprintf(stderr,"\n");
      in=fopen(err,"r");
      if (in!=NULL) {
        while ((c=fgetc(in))!=EOF) fputc(c,stderr);
        fclose(in);
      }
      fprintf(stderr,"\n");
      xlog("peer refused to send; see %s",err);
      return;
    }
    if (xexists(stop)) {
      /* leave the previous staged file in place so that the read
         which follows is a re-read  */
      xlog("STOP seen, leaving %s untouched",XSTAGED);
      XDONE=1;
      return;
    }
    nanosleep(&ts,NULL);
    waited+=XPOLL;
    if (waited>XTIMEOUT) {
      fprintf(stderr,"\nwarp2fluent -exchange: no %s after %.1f s. Either the FLUENT side is not\n"
                     "iterating, or its Execute At End hook list does not hold warp_exchange, or\n"
                     "it is watching a different xchg/. If the peer is merely that slow, raise\n"
                     "XTIMEOUT at the top of warp2fluent.c.\n",want,waited);
      fprintf(stderr,"On a transient run there is a fourth cause, and it is the commonest:\n"
                       "warp_wait_and_load from UDF.c is not selected under Function Hooks ->\n"
                       "Adjust. The FLUENT console then says NOT answering exchange %ld, and\n"
                       "%s/w2f.%ld.installed is missing.\n",XSEQ,XDIR,XSEQ);
      xlog("TIMEOUT after %.1f s, no %s",waited,want);
      return;
    }
  }

  snprintf(payload,sizeof(payload),"%s/f2w.%ld.int",XDIR,XSEQ);
  in =fopen(payload,"rb");
  out=fopen(XSTAGED,"wb");
  if (in==NULL || out==NULL) {
    fprintf(stderr,"\nwarp2fluent -exchange: the peer stamped %s but %s could not be staged as %s: %s\n",
            want,payload,XSTAGED,strerror(errno));
    xlog("could not stage %s as %s: %s",payload,XSTAGED,strerror(errno));
    if (in !=NULL) fclose(in);
    if (out!=NULL) fclose(out);
    return;
  }
  while ((nread=fread(buf,1,sizeof(buf),in))>0) {
    if (fwrite(buf,1,nread,out)!=nread) {
      fprintf(stderr,"\nwarp2fluent -exchange: short write staging %s as %s\n",payload,XSTAGED);
      xlog("short write staging %s as %s",payload,XSTAGED);
      fclose(in); fclose(out);
      return;
    }
  }
  fclose(in);
  if (fclose(out)!=0) {
    fprintf(stderr,"\nwarp2fluent -exchange: could not close %s: %s\n",XSTAGED,strerror(errno));
    xlog("could not close %s: %s",XSTAGED,strerror(errno));
    return;
  }

  /* The clock check.  Both interpolation-file headers carry time= and dt=; CFDWARP's came
     out of the -ii file this call published and FLUENT's is CURRENT_TIME and
     CURRENT_TIMESTEP at the end of the time step it answered from.  A steady CFDWARP
     writes dt=1E+99 and a steady FLUENT dt=1, so the headers say whether either side is
     transient and the call needs no -transient of its own.  Steady on both sides: silent. */
  {
    double ftime=0.0, fdt=0.0;
    char hdr[2048], *at;
    int gott=0, gotd=0;
    in=fopen(XSTAGED,"rb");
    if (in!=NULL) {
      if (fgets(hdr,sizeof(hdr),in)!=NULL) {
        at=strstr(hdr," time="); if (at!=NULL) gott=(sscanf(at+6,"%lf",&ftime)==1);
        at=strstr(hdr," dt=");   if (at!=NULL) gotd=(sscanf(at+4,"%lf",&fdt)==1);
      }
      fclose(in);
    }
    if (!TRANSIENT && !(XCLOCKOK && XWARPDT<1.0e98) && !(gotd && fdt>0.0 && fdt<1.0))
      ;
    else if (!XCLOCKOK)
      fprintf(stdout,"CLOCK: exchange %ld: no time/dt was read from the CFDWARP side.\n",XSEQ);
    else if (!gott || !gotd)
      fprintf(stdout,"CLOCK: exchange %ld: no time/dt in the header of %s.\n",XSEQ,XSTAGED);
    else {
      fprintf(stdout,"CLOCK: exchange %ld: CFDWARP t=%.6E dt=%.6E, FLUENT t=%.6E dt=%.6E\n",
              XSEQ,XWARPTIME,XWARPDT,ftime,fdt);
      if (XWARPDT>=1.0e98)
        /* A steady CFDWARP run writes dt=1E+99 into its own interpolation files */
        fprintf(stdout,"CLOCK: WARNING the CFDWARP side is a STEADY run: dt=%.3E is what\n"
                       "       steady CFDWARP writes, and its time never advances. The two\n"
                       "       halves then share no physical time, so FLUENT's time steps are\n"
                       "       sub-iterations of a steady coupling, not a transient one. Run\n"
                       "       CFDWARP under DualTimeStepping with the same dt as FLUENT.\n",
                XWARPDT);
      else if (fdt<=0.0 || fdt>=1.0)
        fprintf(stdout,"CLOCK: WARNING FLUENT reports dt=%.6E. In a STEADY FLUENT run\n"
                       "       CURRENT_TIMESTEP is 1 s and CURRENT_TIME is 0, so a dt of 1\n"
                       "       here means FLUENT is not transient at all.\n",fdt);
      else if (XWARPDT>0.0 && fabs(fdt-XWARPDT)>1.0e-6*fabs(XWARPDT))
        fprintf(stdout,"CLOCK: WARNING the two dt differ by %.3E s (%.2f per cent of CFDWARP's).\n"
                       "       The exchange is then not time accurate: each side is advancing\n"
                       "       a different amount of physical time per exchange.\n",
                fdt-XWARPDT,100.0*(fdt-XWARPDT)/XWARPDT);
      if (XWARPDT>0.0 && XWARPDT<1.0e98 && fabs(ftime-XWARPTIME)>0.5*XWARPDT)
        fprintf(stdout,"CLOCK: WARNING the two clocks are %.3E s apart, more than half a step.\n"
                       "       One side has taken time steps the other did not.\n",
                ftime-XWARPTIME);
    }
  }

  if (RELAX<1.0) relax_staged();

  snprintf(seqf,sizeof(seqf),"%s/seq",XDIR);
  fp=fopen(seqf,"w");
  if (fp!=NULL) { fprintf(fp,"%ld\n",XSEQ+1); fclose(fp); }
  xlog("answered after %.1f s",waited);
  XDONE=1;
}


/* Turn a CFDWARP variable name into a valid C identifier that FLUENT can use as a profile name */
static void find_valid_c_name(const char *name, char *cname, size_t cnamesize) {
  size_t i, k;
  k = 0;
  for (i = 0; name[i] != '\0' && k + 6 < cnamesize; i++) {
    char c = name[i];
    if ((c >= 'a' && c <= 'z') || (c >= 'A' && c <= 'Z') || (c >= '0' && c <= '9') || c == '_') {
      cname[k++] = c;
    } else if (c == '+') {
      strcpy(&cname[k], "plus");
      k += 4;
    } else if (c == '-') {
      strcpy(&cname[k], "minus");
      k += 5;
    } else if (c == ')') {
      /* dropped */
    } else {
      /* '(' and anything else */
      if (k > 0 && cname[k - 1] != '_') cname[k++] = '_';
    }
  }
  while (k > 0 && cname[k - 1] == '_') k--;
  cname[k] = '\0';
  if (cname[0] == '\0' || (cname[0] >= '0' && cname[0] <= '9')) {
    memmove(cname + 1, cname, strlen(cname) + 1);
    cname[0] = 'v';
  }
}


/*
Build the list of profile names, one per column of the interpolated data file
*/
static void find_profile_names(char **varnames, long numvars, char **cnames) {
  long i, j, n;
  for (i = 0; i < numvars; i++) {
    find_valid_c_name(varnames[i], cnames[i], PROFILENAMELENGTH);
    n = 1;
    for (j = 0; j < i; j++) {
      if (strcmp(cnames[i], cnames[j]) == 0) {
        n++;
        snprintf(cnames[i] + strlen(cnames[i]), PROFILENAMELENGTH - strlen(cnames[i]), "_%ld", n);
        j = -1;
      }
    }
  }
}



/* The full-state LINK of t=2022 posts 92-94.
   FLUENT cell zone -linkzone is a one-cell overlap layer whose state is driven to
   CFDWARP's by linearised penalty sources S = K rho (phi* - phi) on every
   equation, so that the face between it and FLUENT's first solved cells is an
   ordinary interior face whatever the direction of the flow through it.
   Measured in link-43: needs the DENSITY-BASED solver (the pressure-based one
   has no pressure equation to put the mass source on). */
static long fluent_species_index(const char *warpname, char *flname, long flsize);

/* FLUENT accessor, storage and equation of an XK_K/XK_PSI variable */
static const char *xturb_acc(int kind) { return kind==XK_K ? "C_K" : (PSIEPS ? "C_D" : "C_O"); }
static const char *xturb_sv(int kind)  { return kind==XK_K ? "SV_K" : (PSIEPS ? "SV_D" : "SV_O"); }
static const char *xturb_src(int kind) { return kind==XK_K ? "link_k" : (PSIEPS ? "link_epsilon" : "link_omega"); }
static const char *xturb_eqn(int kind) {
  return kind==XK_K ? "Turbulent Kinetic Energy" : (PSIEPS ? "Turbulent Dissipation Rate" : "Specific Dissipation Rate");
}

/* The link-layer sources of the variables beyond the default set, the names
   link_report prints them under, and warp_link_target(), through which
   UDF_fluent2warp.c sends CFDWARP its own value back when FLUENT does not solve
   one of them.  Written only when the -ii file holds such variables. */
static void write_link_sources_extra(FILE *udf, char **varnames, char **cnames, long numvars) {
  long i, j;
  fprintf(udf,
    "/* ===========================================================================\n"
    "   TURBULENCE AND USER-DEFINED SCALARS (t=2022 post 161)\n"
    "   One more penalty source for each CFDWARP variable beyond velocity, P, T and\n"
    "   the species, hooked like the ones above under Cell Zone Conditions -> <link\n"
    "   zone> -> Source Terms, on the equation named here:\n");
  for (i = 0; i < numvars; i++) {
    if (XKIND[i] == XK_K || XKIND[i] == XK_PSI)
      fprintf(udf, "       %-8s %-14s %s\n", varnames[i], xturb_src(XKIND[i]), xturb_eqn(XKIND[i]));
    else if (XKIND[i] == XK_UDS && XUDS[i] >= 0)
      fprintf(udf, "       %-8s link_%-9s User Scalar %ld\n", varnames[i], cnames[i], XUDS[i]);
    else if (XKIND[i] == XK_UDS)
      fprintf(udf, "       %-8s (none)         not given a UDS by -uds\n", varnames[i]);
  }
  fprintf(udf,
    "   k and %s need a turbulence model of that family in FLUENT; the scalars\n"
    "   need Define -> User-Defined -> Scalars with at least %ld of them, defined in\n"
    "   the link zone and in the zone next to it.  On the outer face of the link\n"
    "   layer give the same variables their _profile (turbulence: Specification\n"
    "   Method K and %s; scalars: Specified Value).\n"
    "   A variable FLUENT does not solve has no equation to hook a source on; it is\n"
    "   then not taken from FLUENT at all, and UDF_fluent2warp.c sends CFDWARP T for\n"
    "   Tv and Te, and CFDWARP's own value across the link for the rest.  The\n"
    "   penalty is K rho for the scalars too, whatever their own equation is.\n"
    "   =========================================================================== */\n"
    "#define WARP_NEXTRA %ld\n"
    "const char *warp_xname[WARP_NEXTRA] = {",
    PSIEPS ? "psi (epsilon)" : "psi (omega)", XNUDS, PSIEPS ? "Epsilon" : "Omega", XNEXTRA);
  for (i = 0, j = 0; i < numvars; i++) {
    if (XKIND[i] == XK_DEFAULT) continue;
    fprintf(udf, "%s\"%s\"", j ? ", " : "", varnames[i]);
    j++;
  }
  fprintf(udf, "};\n\n");
  for (i = 0; i < numvars; i++) {
    if (XKIND[i] == XK_K || XKIND[i] == XK_PSI)
      fprintf(udf,
        "DEFINE_SOURCE(%s, c, t, dS, eqn)\n"
        "{\n"
        "    int r = warp_cell_row(c, t);\n"
        "    dS[eqn] = -WARP_LINK_K * C_R(c, t);\n"
        "    if (r < 0) return 0.0;\n"
        "    return WARP_LINK_K * C_R(c, t) * (warp_%s[r] - %s(c, t));\n"
        "}\n\n", xturb_src(XKIND[i]), cnames[i], xturb_acc(XKIND[i]));
    else if (XKIND[i] == XK_UDS && XUDS[i] >= 0)
      fprintf(udf,
        "/* %s -> User Scalar %ld */\n"
        "DEFINE_SOURCE(link_%s, c, t, dS, eqn)\n"
        "{\n"
        "    int r = warp_cell_row(c, t);\n"
        "    dS[eqn] = -WARP_LINK_K * C_R(c, t);\n"
        "    if (r < 0) return 0.0;\n"
        "    return WARP_LINK_K * C_R(c, t) * (warp_%s[r] - C_UDSI(c, t, %ld));\n"
        "}\n\n", varnames[i], XUDS[i], cnames[i], cnames[i], XUDS[i]);
  }
  fprintf(udf,
    "/* CFDWARP's value of variable v (its column in this file's list) at link\n"
    "   cell c.  UDF_fluent2warp.c sends it back for a variable FLUENT does not\n"
    "   solve, which keeps that variable at zero gradient across the link.  This\n"
    "   is the one symbol the two generated files share, so with such variables\n"
    "   both have to be COMPILED into one library.  1e301 when there is no row:\n"
    "   the record is then refused as not finite rather than sent wrong. */\n"
    "double warp_link_target(int v, cell_t c, Thread *t)\n"
    "{\n"
    "    int r = warp_cell_row(c, t);\n"
    "    if (r < 0) return 1.0e301;\n"
    "    switch (v) {\n");
  for (i = 0; i < numvars; i++)
    if (XKIND[i] != XK_DEFAULT)
      fprintf(udf, "        case %ld: return warp_%s[r];\n", i, cnames[i]);
  fprintf(udf,
    "    }\n"
    "    return 1.0e301;\n"
    "}\n\n");
}

/* the per-cell lines link_report gets for those variables */
static void write_link_report_extra(FILE *udf, char **cnames, long numvars) {
  long i, j;
  for (i = 0, j = 0; i < numvars; i++) {
    if (XKIND[i] == XK_DEFAULT) continue;
    if (XKIND[i] == XK_K || XKIND[i] == XK_PSI)
      fprintf(udf,
        "        if (NNULLP(THREAD_STORAGE(t, %s))) { hx[%ld] = 1; ex[%ld] = MAX(ex[%ld], fabs(%s(c, t) - warp_%s[r])); }\n",
        xturb_sv(XKIND[i]), j, j, j, xturb_acc(XKIND[i]), cnames[i]);
    else if (XUDS[i] >= 0)
      fprintf(udf,
        "        if (N_UDS > %ld && NNULLP(THREAD_STORAGE(t, SV_UDS_I(%ld)))) { hx[%ld] = 1; ex[%ld] = MAX(ex[%ld], fabs(C_UDSI(c, t, %ld) - warp_%s[r])); }\n",
        XUDS[i], XUDS[i], j, j, j, XUDS[i], cnames[i]);
    j++;
  }
}

static void write_link_sources(FILE *udf, char **varnames, char **cnames, long numvars, long numdim) {
  long i, iu=-1, iv=-1, iw=-1, ip=-1, it=-1, fidx;
  char flname[64];
  for (i = 0; i < numvars; i++) {
    if (strcmp(varnames[i], "V[0]") == 0 || strcmp(varnames[i], "V_X") == 0) iu = i;
    else if (strcmp(varnames[i], "V[1]") == 0 || strcmp(varnames[i], "V_Y") == 0) iv = i;
    else if (strcmp(varnames[i], "V[2]") == 0 || strcmp(varnames[i], "V_Z") == 0) iw = i;
    else if (strcmp(varnames[i], "P") == 0) ip = i;
    else if (strcmp(varnames[i], "T") == 0) it = i;
  }
  if (iu < 0 || iv < 0 || ip < 0 || it < 0 || (numdim == 3 && iw < 0)) {
    fprintf(stderr, "\n\nThe link needs V[0], V[1]%s, P and T among the interpolated variables.\n\n",
            numdim == 3 ? ", V[2]" : "");
    exit(EXIT_FAILURE);
  }
  fprintf(udf,
    "/* ===========================================================================\n"
    "   LINK LAYER (warp2fluent -linkzone %d)\n"
    "   Cell zone WARP_LINK_ZONE is one cell layer whose centres sit on the CFDWARP\n"
    "   node plane written into %s.  Its state is driven to CFDWARP's by the\n"
    "   linearised penalty sources below, one per equation, hooked under\n"
    "   Cell Zone Conditions -> <link zone> -> Source Terms:\n"
    "       Mass            link_mass\n"
    "       X/Y%s Momentum   link_xmom, link_ymom%s\n"
    "       Energy          link_energy\n"
    "       each species    link_<species>   (none for a single-species case)\n"
    "   S = K rho (phi* - phi), dS/dphi = -K rho, so the error in the layer falls as\n"
    "   1/K.  The mass source drives rho to rho(P*,T*) at the cell's own\n"
    "   composition.  Use the DENSITY-BASED solver: under the pressure-based one\n"
    "   nothing holds the pressure of the layer (link-43, Table 66).\n"
    "   Operating pressure must be 0: P* is absolute and C_P is gauge.\n"
    "   Select link_report under Execute At End to print how well the layer is\n"
    "   held every WARP_LINK_EVERY iterations.\n"
    "   =========================================================================== */\n"
    "/* The penalty rate.  The error in the layer falls as 1/K: at 1e10 1/s it was\n"
    "   7e-5 m/s and 0.017 Pa in link-43, and every coupled link run used 1e10. */\n"
    "#define WARP_LINK_K      1.0E+10   /* 1/s */\n"
    "#define WARP_LINK_ZONE   %d\n"
    "#define WARP_LINK_EVERY  100\n"
    "#define WARP_LINK_POP    0.0\n\n",
    LINKZONE, "WARP_FILE", numdim == 3 ? "/Z" : "", numdim == 3 ? ", link_zmom" : "",
    LINKZONE);
  fprintf(udf,
    "/* cell -> row of the data file, cached per thread; rebuilt after every load */\n"
    "Thread *warp_cthread = NULL;\n"
    "int     warp_cgen    = -1;\n"
    "int     warp_loadgen = 0;\n"
    "int     warp_cmap[WARP_MAXFACE];\n\n"
    "int warp_cell_row(cell_t c, Thread *t)\n"
    "{\n"
    "    real xc[ND_ND];\n"
    "    cell_t cc;\n"
    "    if (!warp_loaded) { warp_load(); warp_loadgen = warp_loadgen + 1; }\n"
    "    if (!warp_loaded) return -1;\n"
    "    if (t != warp_cthread || warp_cgen != warp_loadgen) {\n"
    "        warp_cthread = t;\n"
    "        warp_cgen = warp_loadgen;\n"
    "        begin_c_loop_all(cc, t)\n"
    "        {\n"
    "            if (cc < WARP_MAXFACE) {\n"
    "                C_CENTROID(xc, cc, t);\n"
    "                warp_cmap[cc] = %s;\n"
    "            }\n"
    "        }\n"
    "        end_c_loop_all(cc, t)\n"
    "    }\n"
    "    if (c < WARP_MAXFACE) return warp_cmap[c];\n"
    "    C_CENTROID(xc, c, t);\n"
    "    return %s;\n"
    "}\n\n",
    numdim == 3 ? "warp_nearest(xc[0], xc[1], xc[2])" : "warp_nearest(xc[0], xc[1])",
    numdim == 3 ? "warp_nearest(xc[0], xc[1], xc[2])" : "warp_nearest(xc[0], xc[1])");
  /* momentum */
  {
    const char *mn[3] = {"link_xmom", "link_ymom", "link_zmom"};
    const char *acc[3] = {"C_U", "C_V", "C_W"};
    long ix[3]; ix[0] = iu; ix[1] = iv; ix[2] = iw;
    for (i = 0; i < numdim; i++)
      fprintf(udf,
        "DEFINE_SOURCE(%s, c, t, dS, eqn)\n"
        "{\n"
        "    int r = warp_cell_row(c, t);\n"
        "    dS[eqn] = -WARP_LINK_K * C_R(c, t);\n"
        "    if (r < 0) return 0.0;\n"
        "    return WARP_LINK_K * C_R(c, t) * (warp_%s[r] - %s(c, t));\n"
        "}\n\n", mn[i], cnames[ix[i]], acc[i]);
  }
  fprintf(udf,
    "DEFINE_SOURCE(link_energy, c, t, dS, eqn)\n"
    "{\n"
    "    int r = warp_cell_row(c, t);\n"
    "    dS[eqn] = -WARP_LINK_K * C_R(c, t) * C_CP(c, t);\n"
    "    if (r < 0) return 0.0;\n"
    "    return WARP_LINK_K * C_R(c, t) * C_CP(c, t) * (warp_%s[r] - C_T(c, t));\n"
    "}\n\n"
    "/* mass: drive rho to rho(P*, T*) at the cell's own composition */\n"
    "DEFINE_SOURCE(link_mass, c, t, dS, eqn)\n"
    "{\n"
    "    int r = warp_cell_row(c, t);\n"
    "    real P = C_P(c, t) + WARP_LINK_POP;\n"
    "    dS[eqn] = -WARP_LINK_K * C_R(c, t) / P;\n"
    "    if (r < 0) return 0.0;\n"
    "    return WARP_LINK_K * (C_R(c, t) * (warp_%s[r] / P) * (C_T(c, t) / warp_%s[r]) - C_R(c, t));\n"
    "}\n\n", cnames[it], cnames[ip], cnames[it]);
  /* species: every CFDWARP species that -fluentspecies maps to a non-bulk FLUENT one */
  for (i = 0; i < numvars; i++) {
    if (strncmp(varnames[i], "w_", 2) != 0) continue;
    fidx = fluent_species_index(varnames[i], flname, (long)sizeof(flname));
    if (fidx < 0) continue;
    if (FLSPEC_NFL < 2 || fidx == FLSPEC_NFL - 1) continue;   /* no species model, or bulk */
    fprintf(udf,
      "DEFINE_SOURCE(link_%s, c, t, dS, eqn)\n"
      "{\n"
      "    int r = warp_cell_row(c, t);\n"
      "    dS[eqn] = -WARP_LINK_K * C_R(c, t);\n"
      "    if (r < 0) return 0.0;\n"
      "    return WARP_LINK_K * C_R(c, t) * (warp_%s[r] - C_YI(c, t, %ld));\n"
      "}\n\n", cnames[i], cnames[i], fidx);
  }
  /* turbulence and user-defined scalars, t=2022 post 161 */
  if (XNEXTRA > 0) write_link_sources_extra(udf, varnames, cnames, numvars);
  /* report */
  fprintf(udf,
    "/* how well the layer is held, and how much of it is reversed */\n"
    "DEFINE_EXECUTE_AT_END(link_report)\n"
    "{\n"
    "#if !RP_HOST\n"
    "    Domain *d = Get_Domain(1);\n"
    "    Thread *t = Lookup_Thread(d, WARP_LINK_ZONE);\n"
    "    cell_t c;\n"
    "    int r, n = 0, nrev = 0, nrevt = 0;\n"
    "    real eu = 0.0, ev = 0.0, eP = 0.0, eT = 0.0;\n");
  if (XNEXTRA > 0)
    fprintf(udf,
      "    real ex[WARP_NEXTRA];   /* largest |phi - phi*| of each extra variable */\n"
      "    int  hx[WARP_NEXTRA];   /* 1 if FLUENT solves it in this zone          */\n"
      "    int  m;\n"
      "    for (m = 0; m < WARP_NEXTRA; m++) { ex[m] = 0.0; hx[m] = 0; }\n");
  fprintf(udf,
    "    if (N_ITER %% WARP_LINK_EVERY != 0) return;\n"
    "    if (!Data_Valid_P() || t == NULL) return;\n"
    "    begin_c_loop_int(c, t)\n"
    "    {\n"
    "        r = warp_cell_row(c, t);\n"
    "        if (r < 0) continue;\n"
    "        eu = MAX(eu, fabs(C_U(c, t) - warp_%s[r]));\n"
    "        ev = MAX(ev, fabs(C_V(c, t) - warp_%s[r]));\n"
    "        eP = MAX(eP, fabs(C_P(c, t) + WARP_LINK_POP - warp_%s[r]));\n"
    "        eT = MAX(eT, fabs(C_T(c, t) - warp_%s[r]));\n"
    "        if (warp_%s[r] < 0.0) nrevt++;\n"
    "        if (C_U(c, t) < 0.0) nrev++;\n",
    cnames[iu], cnames[iv], cnames[ip], cnames[it], cnames[iu]);
  if (XNEXTRA > 0) write_link_report_extra(udf, cnames, numvars);
  fprintf(udf,
    "        n++;\n"
    "    }\n"
    "    end_c_loop_int(c, t)\n"
    "    eu = PRF_GRHIGH1(eu); ev = PRF_GRHIGH1(ev); eP = PRF_GRHIGH1(eP); eT = PRF_GRHIGH1(eT);\n"
    "    n = PRF_GISUM1(n); nrev = PRF_GISUM1(nrev); nrevt = PRF_GISUM1(nrevt);\n");
  if (XNEXTRA > 0)
    fprintf(udf,
      "    for (m = 0; m < WARP_NEXTRA; m++) { ex[m] = PRF_GRHIGH1(ex[m]); hx[m] = PRF_GIHIGH1(hx[m]); }\n");
  fprintf(udf,
    "    if (I_AM_NODE_ZERO_P)\n"
    "        Message(\"link: it %%d  %%d cells  max|du| %%.3e  |dv| %%.3e  |dP| %%.3e  |dT| %%.3e  reversed %%d (target %%d)\\n\",\n"
    "                N_ITER, n, eu, ev, eP, eT, nrev, nrevt);\n");
  if (XNEXTRA > 0)
    fprintf(udf,
      "    if (I_AM_NODE_ZERO_P)\n"
      "        for (m = 0; m < WARP_NEXTRA; m++) {\n"
      "            if (hx[m]) Message(\"link:   max|d%%s| %%.3e\\n\", warp_xname[m], ex[m]);\n"
      "            else Message(\"link:   %%s not solved by FLUENT in the link zone\\n\", warp_xname[m]);\n"
      "        }\n");
  fprintf(udf,
    "#endif\n"
    "}\n\n");
}

/*
This function writes the UDF that is loaded through Define -> User-Defined ->
Functions->Compiled in the FLUENT GUI.

varnames/cnames hold the fluid variables followed by the EMField ones, in the
same order as the columns of the interpolated data file.
*/
void write_udf_file(const char *udf_filename, char **varnames, char **cnames, long numvars,
                    long numdim, const char *interpolated_filename, long numfaces) {
  FILE *udf;
  long i;
  char abspath[PATH_MAX + 1];
  const char *basename_ptr, *slash;

  udf = fopen(udf_filename, "w");
  if (!udf) {
    fprintf(stderr, "Could not open %s for writing\n", udf_filename);
    return;
  }

  if (realpath(interpolated_filename, abspath) == NULL) {
    strncpy(abspath, interpolated_filename, PATH_MAX);
    abspath[PATH_MAX] = '\0';
  }
  basename_ptr = interpolated_filename;
  for (slash = interpolated_filename; *slash != '\0'; slash++) {
    if (*slash == '/' || *slash == '\\') basename_ptr = slash + 1;
  }

  fprintf(udf,
    "/* -------------------------------------------------------------------------\n"
    "   FLUENT UDF generated by CFDWARP tools/warp2fluent.c -- do not edit by hand,\n"
    "   it is rewritten every time warp2fluent runs.\n"
    "\n"
    "   HOW TO LOAD IT\n"
    "     1. put this file and %s in the directory FLUENT was\n"
    "        started from (File -> Read -> Case shows it; /file/show-configuration\n"
    "        in the text console prints the working directory).\n"
    "     2. Define -> User-Defined -> Functions -> Compiled..., pick this file\n"
    "        and UDF_fluent2warp.c, press Build, then Load. No editing is needed.\n"
    "     3. Cell Zone Conditions -> the link zone -> Source Terms: one link_\n"
    "        source per equation, see the LINK LAYER block at the end.\n"
    "     4. the outer face of the link layer (a velocity inlet): pick the\n"
    "        matching entry from each drop-down list (they all end in _profile).\n"
    "        Its face values feed the gradient of the link cells, so it matters.\n"
    "     5. Function Hooks -> Execute At End: warp_reload_at_end, warp_exchange\n"
    "        (UDF_fluent2warp.c) and link_report; in a transient run also\n"
    "        warp_wait_and_load under Adjust.\n"
    "\n"
    "   Re-running warp2fluent for a new time step only needs step 3 again: the UDF\n"
    "   does not have to be recompiled as long as the variable list is unchanged.\n"
    "\n"
    "   IF THE INTERPRETER REFUSES SOMETHING, in the order worth trying:\n"
    "     - a complaint about Message or CX_Message: the WARP_PRINT line below is\n"
    "       already set to printf; set it to warp_noop if printf is refused too.\n"
    "     - a complaint about warp_thread or Thread: set warp_usecache to 0. The\n"
    "       UDF then searches per face per call, which is correct but slower.\n"
    "     - anything else: load it as a compiled UDF instead. The file is written\n"
    "       so that the same source works either way; for a compiled build set\n"
    "       WARP_PRINT to Message, which is also what a parallel run needs.\n"
    "\n"
    "   NOTE ON PRESSURE: P below is the absolute static pressure in Pa. FLUENT\n"
    "   pressure boundary conditions are specified as gauge pressure relative to\n"
    "   the operating pressure, so either set the operating pressure to 0 or\n"
    "   subtract it yourself.\n"
    "\n"
    "   PROFILES DEFINED HERE (CFDWARP name -> FLUENT profile name)\n",
    basename_ptr);
  for (i = 0; i < numvars; i++) {
    fprintf(udf, "     %-20s -> %s_profile\n", varnames[i], cnames[i]);
  }
  fprintf(udf,
    "   ------------------------------------------------------------------------- */\n\n");

  fprintf(udf, "#include \"udf.h\"\n\n");

  fprintf(udf,
    "/* The data file is looked for in FLUENT's working directory first, then at\n"
    "   the absolute path it was generated at. Change these two lines only if you\n"
    "   moved the file somewhere else. On Windows write the path as\n"
    "   \"C:\\\\Users\\\\you\\\\case\\\\%s\". */\n", basename_ptr);
  fprintf(udf, "#define WARP_FILE     \"%s\"\n", basename_ptr);
  fprintf(udf, "#define WARP_FILE_ALT \"%s\"\n\n", abspath);

  /* Stamp the UDF with where and when it was generated. */
  {
    char gendir[PATH_MAX + 1];
    char gentime[64];
    char *cut;
    time_t now;
    struct tm *lt;
    strncpy(gendir, abspath, PATH_MAX);
    gendir[PATH_MAX] = '\0';
    cut = strrchr(gendir, '/');
    if (cut != NULL) { if (cut == gendir) cut[1] = '\0'; else *cut = '\0'; }
    else strcpy(gendir, ".");
    now = time(NULL);
    lt = localtime(&now);
    if (lt == NULL || strftime(gentime, sizeof(gentime), "%Y-%m-%d %H:%M:%S", lt) == 0)
      strcpy(gentime, "unknown");
    fprintf(udf, "/* Where and when this file was generated. Nothing reads these but the\n"
                 "   banner in warp_load(); they are here so that the FLUENT console can\n"
                 "   name the UDF it is actually running. */\n");
    fprintf(udf, "#define WARP_GEN_DIR  \"%s\"\n", gendir);
    fprintf(udf, "#define WARP_GEN_TIME \"%s\"\n\n", gentime);
  }

  fprintf(udf,
    "/* Where the messages of this UDF go. FLUENT's interpreter on some builds\n"
    "   refuses Message, because Message resolves to CX_Message and that symbol is\n"
    "   looked up when the file is loaded; printf is built into the interpreter and\n"
    "   works there. Set the line below to exactly one of:\n"
    "       printf      interpreted UDF, serial              (default)\n"
    "       Message     compiled UDF, and any parallel run\n"
    "       warp_noop   silent, if the interpreter refuses both\n"
    "   Nothing else in this file depends on the choice. */\n"
    "#define WARP_PRINT printf\n"
    "\n"
    "/* Old-style empty parameter list on purpose: it takes whatever WARP_PRINT is\n"
    "   called with and discards it. Unused unless WARP_PRINT is set to it. */\n"
    "void warp_noop() { }\n\n");

  fprintf(udf, "/* set to 0 if the interpreter refuses the cached face map below */\n");
  fprintf(udf, "int warp_usecache = 1;\n\n");

  fprintf(udf, "#define WARP_NPTS     %ld   /* rows in %s */\n", numfaces, basename_ptr);
  fprintf(udf, "#define WARP_NVAR     %ld\n", numvars);
  fprintf(udf, "#define WARP_MAXFACE  %ld   /* face-index bound of the cached map */\n\n",
          2 * numfaces + 64);

  fprintf(udf, "int   warp_ndata  = 0;\n");
  fprintf(udf, "int   warp_loaded = 0;\n");
  fprintf(udf,
    "/* The profile data are held as WARP_REAL and read with WARP_SCANF. Both were\n"
    "   float and \"%%e\" up to 2026-08-24, which is about 7 significant digits, and\n"
    "   that is not enough for a run coupled through this file: the pressure sent\n"
    "   back to CFDWARP then wobbles at the 1e-3 Pa level from one exchange to the\n"
    "   next, CFDWARP's ximax floors two decades above its own xiverge, and the\n"
    "   coupled run cannot terminate on its own convergence test. Put both lines\n"
    "   back to float and \"%%e\" if the interpreter refuses the double form. */\n"
    "#define WARP_REAL  double\n"
    "#define WARP_SCANF \"%%le\"\n"
    "\n");
  fprintf(udf, "WARP_REAL warp_d2     = 0.0;   /* squared distance found by warp_nearest */\n");
  fprintf(udf, "WARP_REAL warp_x[WARP_NPTS];\n");
  fprintf(udf, "WARP_REAL warp_y[WARP_NPTS];\n");
  if (numdim == 3) fprintf(udf, "WARP_REAL warp_z[WARP_NPTS];\n");
  fprintf(udf, "int   warp_sorted[WARP_NPTS];\n");
  for (i = 0; i < numvars; i++) {
    fprintf(udf, "WARP_REAL warp_%s[WARP_NPTS];   /* %s */\n", cnames[i], varnames[i]);
  }
  fprintf(udf, "\n");

  /* ---------------- reader ---------------- */
  fprintf(udf,
    "/* read the interpolated data file, then index-sort the points by x so that\n"
    "   warp_nearest below can binary-search instead of scanning all of them */\n"
    "void warp_load(void)\n"
    "{\n"
    "    FILE *fp;\n"
    "    int n, gap, i, j, t;\n"
    "    int from_alt;\n"
    "    WARP_REAL extra;\n"
    "\n"
    "    warp_ndata  = 0;\n"
    "    warp_loaded = 0;\n"
    "    from_alt    = 0;\n"
    "    fp = fopen(WARP_FILE, \"r\");\n"
    "    if (fp == NULL) {\n"
    "        fp = fopen(WARP_FILE_ALT, \"r\");\n"
    "        if (fp != NULL) from_alt = 1;\n"
    "    }\n"
    "    if (fp == NULL) {\n"
    "        WARP_PRINT(\"warp2fluent: ERROR could not open %%s in the working directory\\n\", WARP_FILE);\n"
    "        WARP_PRINT(\"warp2fluent:       nor %%s\\n\", WARP_FILE_ALT);\n"
    "        WARP_PRINT(\"warp2fluent:       this UDF was generated %%s in %%s\\n\", WARP_GEN_TIME, WARP_GEN_DIR);\n"
    "        WARP_PRINT(\"warp2fluent:       if that is not the folder you are running in, FLUENT is\\n\");\n"
    "        WARP_PRINT(\"warp2fluent:       compiling an old UDF.c and not the one you just generated\\n\");\n"
    "        return;\n"
    "    }\n"
    "    n = 0;\n"
    "    while (n < WARP_NPTS) {\n");
  if (numdim == 3) {
    fprintf(udf, "        if (fscanf(fp, WARP_SCANF \" \" WARP_SCANF \" \" WARP_SCANF, &warp_x[n], &warp_y[n], &warp_z[n]) != 3) break;\n");
  } else {
    fprintf(udf, "        if (fscanf(fp, WARP_SCANF \" \" WARP_SCANF, &warp_x[n], &warp_y[n]) != 2) break;\n");
  }
  for (i = 0; i < numvars; i++) {
    fprintf(udf, "        if (fscanf(fp, WARP_SCANF, &warp_%s[n]) != 1) break;\n", cnames[i]);
  }
  fprintf(udf,
    "        n++;\n"
    "    }\n"
    "    /* The loop above stops at WARP_NPTS, so a file with MORE rows than this\n"
    "       UDF was written for used to load silently, taking the first WARP_NPTS\n"
    "       of them -- which is the wrong face for every one of them.  That is what\n"
    "       happens when warp2fluent is re-run against a different -m mesh than the\n"
    "       one the UDF was generated from.  One more read tells the two apart. */\n"
    "    if (n == WARP_NPTS && fscanf(fp, WARP_SCANF, &extra) == 1) n = WARP_NPTS + 1;\n"
    "    fclose(fp);\n"
    "    if (n > WARP_NPTS) {\n"
    "        WARP_PRINT(\"warp2fluent: ERROR %%s holds more than the %%d rows this UDF was\\n\", WARP_FILE, WARP_NPTS);\n"
    "        WARP_PRINT(\"warp2fluent:       written for. It was made from a different FLUENT mesh:\\n\");\n"
    "        WARP_PRINT(\"warp2fluent:       re-run warp2fluent with the -m mesh of THIS zone and\\n\");\n"
    "        WARP_PRINT(\"warp2fluent:       reload both UDFs. Nothing has been loaded.\\n\");\n"
    "        warp_ndata = 0;\n"
    "        return;\n"
    "    }\n"
    "    warp_ndata = n;\n"
    "    if (n != WARP_NPTS) {\n"
    "        WARP_PRINT(\"warp2fluent: WARNING read %%d complete rows but this UDF was written for %%d.\\n\", n, WARP_NPTS);\n"
    "        WARP_PRINT(\"warp2fluent:         the data file and the UDF are out of step -- regenerate both.\\n\");\n"
    "    }\n"
    "    if (n <= 0) return;\n"
    "\n"
    "    for (i = 0; i < n; i++) warp_sorted[i] = i;\n"
    "    gap = n / 2;\n"
    "    while (gap > 0) {\n"
    "        for (i = gap; i < n; i++) {\n"
    "            t = warp_sorted[i];\n"
    "            j = i;\n"
    "            while (j >= gap && warp_x[warp_sorted[j - gap]] > warp_x[t]) {\n"
    "                warp_sorted[j] = warp_sorted[j - gap];\n"
    "                j = j - gap;\n"
    "            }\n"
    "            warp_sorted[j] = t;\n"
    "        }\n"
    "        gap = gap / 2;\n"
    "    }\n"
    "    warp_loaded = 1;\n"
    "    WARP_PRINT(\"warp2fluent: read %%d points, %%d variables per point\\n\", n, WARP_NVAR);\n"
    "    WARP_PRINT(\"warp2fluent: UDF generated %%s in %%s\\n\", WARP_GEN_TIME, WARP_GEN_DIR);\n"
    "    if (from_alt) {\n"
    "        WARP_PRINT(\"warp2fluent: WARNING %%s was not in the working directory, so the\\n\", WARP_FILE);\n"
    "        WARP_PRINT(\"warp2fluent: WARNING profiles above were read from the absolute path\\n\");\n"
    "        WARP_PRINT(\"warp2fluent: WARNING %%s\\n\", WARP_FILE_ALT);\n"
    "        WARP_PRINT(\"warp2fluent: WARNING frozen into this UDF when it was generated. That\\n\");\n"
    "        WARP_PRINT(\"warp2fluent: WARNING file belongs to another run and is not updated by\\n\");\n"
    "        WARP_PRINT(\"warp2fluent: WARNING the exchange, so the coupling is not converging on\\n\");\n"
    "        WARP_PRINT(\"warp2fluent: WARNING anything. Regenerate the UDFs in this folder.\\n\");\n"
    "    } else {\n"
    "        WARP_PRINT(\"warp2fluent: %%s read from the working directory\\n\", WARP_FILE);\n"
    "    }\n"
    "}\n\n");

  /* ---------------- nearest point ---------------- */
  if (numdim == 3) {
    fprintf(udf, "int warp_nearest(float xf, float yf, float zf)\n");
  } else {
    fprintf(udf, "int warp_nearest(float xf, float yf)\n");
  }
  fprintf(udf,
    "{\n"
    "    int lo, hi, mid, l, r, k, best;\n"
    "    float dx, dy%s, d2, bd2;\n"
    "\n"
    "    best = -1;\n"
    "    bd2  = 1.0e30;\n"
    "    warp_d2 = 0.0;\n"
    "    if (warp_ndata <= 0) return -1;\n"
    "\n"
    "    lo = 0;\n"
    "    hi = warp_ndata;\n"
    "    while (lo < hi) {\n"
    "        mid = (lo + hi) / 2;\n"
    "        if (warp_x[warp_sorted[mid]] < xf) lo = mid + 1; else hi = mid;\n"
    "    }\n"
    "    r = lo;\n"
    "    l = lo - 1;\n"
    "    while (r < warp_ndata || l >= 0) {\n"
    "        if (r < warp_ndata) {\n"
    "            k  = warp_sorted[r];\n"
    "            dx = warp_x[k] - xf;\n"
    "            if (dx * dx > bd2) {\n"
    "                r = warp_ndata;\n"
    "            } else {\n"
    "                dy = warp_y[k] - yf;\n"
    "%s"
    "                if (d2 < bd2) { bd2 = d2; best = k; }\n"
    "                r = r + 1;\n"
    "            }\n"
    "        }\n"
    "        if (l >= 0) {\n"
    "            k  = warp_sorted[l];\n"
    "            dx = warp_x[k] - xf;\n"
    "            if (dx * dx > bd2) {\n"
    "                l = -1;\n"
    "            } else {\n"
    "                dy = warp_y[k] - yf;\n"
    "%s"
    "                if (d2 < bd2) { bd2 = d2; best = k; }\n"
    "                l = l - 1;\n"
    "            }\n"
    "        }\n"
    "    }\n"
    "    warp_d2 = bd2;\n"
    "    return best;\n"
    "}\n\n",
    (numdim == 3 ? ", dz" : ""),
    (numdim == 3 ? "                dz = warp_z[k] - zf;\n"
                   "                d2 = dx * dx + dy * dy + dz * dz;\n"
                 : "                d2 = dx * dx + dy * dy;\n"),
    (numdim == 3 ? "                dz = warp_z[k] - zf;\n"
                   "                d2 = dx * dx + dy * dy + dz * dz;\n"
                 : "                d2 = dx * dx + dy * dy;\n"));

  /* ---------------- face map ---------------- */
  fprintf(udf,
    "/* The nearest-point search only depends on the geometry, so it is done once\n"
    "   per zone and reused by every profile on that zone and by every iteration.\n"
    "   Without this, each of the %ld profiles repeats the search on every call. */\n"
    "Thread *warp_thread = NULL;\n"
    "int     warp_mapok  = 0;\n"
    "int     warp_map[WARP_MAXFACE];\n\n", numvars);

  fprintf(udf,
    "void warp_prepare(Thread *t)\n"
    "{\n"
    "    face_t f;\n"
    "    real xyz[ND_ND];\n"
    "    int idx, n, over;\n"
    "    float worst;\n"
    "\n"
    "    if (!warp_loaded) warp_load();\n"
    "    if (warp_usecache && warp_loaded && t != warp_thread) {\n"
    "        warp_thread = t;\n"
    "        warp_mapok  = 1;\n"
    "        n = 0; over = 0; worst = 0.0;\n"
    "        begin_f_loop(f, t)\n"
    "        {\n"
    "            F_CENTROID(xyz, f, t);\n");
  if (numdim == 3) {
    fprintf(udf, "            idx = warp_nearest(xyz[0], xyz[1], (ND_ND > 2 ? xyz[2] : 0.0));\n");
  } else {
    fprintf(udf, "            idx = warp_nearest(xyz[0], xyz[1]);\n");
  }
  fprintf(udf,
    "            if (warp_d2 > worst) worst = warp_d2;\n"
    "            if (f < WARP_MAXFACE) warp_map[f] = idx; else over = 1;\n"
    "            n = n + 1;\n"
    "        }\n"
    "        end_f_loop(f, t)\n"
    "        if (over) {\n"
    "            warp_mapok = 0;\n"
    "            WARP_PRINT(\"warp2fluent: WARNING zone has more faces than WARP_MAXFACE, map disabled\\n\");\n"
    "        }\n"
    "        WARP_PRINT(\"warp2fluent: matched %%d faces of this zone, largest gap %%.3e m\\n\", n, sqrt(worst));\n"
    "    }\n"
    "}\n\n");

  fprintf(udf,
    "int warp_index(Thread *t, face_t f)\n"
    "{\n"
    "    real xyz[ND_ND];\n"
    "\n"
    "    if (warp_usecache && warp_mapok && t == warp_thread && f < WARP_MAXFACE) return warp_map[f];\n"
    "    F_CENTROID(xyz, f, t);\n");
  if (numdim == 3) {
    fprintf(udf, "    return warp_nearest(xyz[0], xyz[1], (ND_ND > 2 ? xyz[2] : 0.0));\n");
  } else {
    fprintf(udf, "    return warp_nearest(xyz[0], xyz[1]);\n");
  }
  fprintf(udf, "}\n\n");

  /* ---------------- on-demand loader ---------------- */
  fprintf(udf,
    "/* Execute on Demand entry: reloads the data file and drops the cached map,\n"
    "   so a new warp2fluent output can be picked up without recompiling. */\n"
    "DEFINE_ON_DEMAND(warp_load_data)\n"
    "{\n"
    "    warp_load();\n"
    "    warp_thread = NULL;\n"
    "    warp_mapok  = 0;\n"
    "}\n\n");

  /* ---------------- automatic reload during a coupled run ---------------- */
  fprintf(udf,
    "/* ---- automatic reload during a coupled run -------------------------------\n"
    "   Does by itself what pressing warp_load_data does by hand: it watches the\n"
    "   xchg/w2f.<n>.ready stamps that warp2fluent -exchange publishes and\n"
    "   re-reads WARP_FILE the moment exchange n is on disk.  Without it FLUENT\n"
    "   would serve the profile of exchange 0 for the whole run.\n"
    "\n"
    "   It sits in THIS file, not in UDF_fluent2warp.c, because warp_load(),\n"
    "   warp_thread and warp_mapok are file-scope symbols of this file and an\n"
    "   INTERPRETED UDF cannot see another interpreted file's symbols.  The two\n"
    "   generated files coordinate through the exchange directory, never through C,\n"
    "   so each one loads on its own and both work interpreted or compiled.\n"
    "\n"
    "   SELECT BOTH Execute-At-End functions under Define -> User-Defined ->\n"
    "   Function Hooks -> Execute At End: warp_reload_at_end from this file and\n"
    "   warp_exchange from UDF_fluent2warp.c.  That list accepts several entries.\n"
    "   WARP_COUPLED 0 (set it by hand, here and in UDF_fluent2warp.c) is a FLUENT\n"
    "   run with no CFDWARP on the other end; the profiles then only change when you\n"
    "   press warp_load_data.\n"
    "   The function below is compiled either way -- see the note on it.\n"
    "\n"
    "   IN A TRANSIENT RUN warp_reload_at_end is NOT the hook that installs the\n"
    "   profile -- warp_wait_and_load below is, and it has to be selected under\n"
    "   Function Hooks -> Adjust.  See the block above it for why. */\n"
    "#define WARP_COUPLED   %d   /* 0: FLUENT alone, see above */\n"
    "#define WARP_XCHG      \"xchg\"   /* same directory warp2fluent -exchange uses */\n"
    "\n"
    "/* ---- steady or transient -------------------------------------------------\n"
    "   FLUENT calls Execute At End once per ITERATION when the solver is steady\n"
    "   and once per TIME STEP when it is transient.  Nothing in the API says\n"
    "   which one is happening, so it is set here, by warp2fluent -transient, and\n"
    "   the same value is baked into UDF_fluent2warp.c.\n"
    "     WARP_TRANSIENT 0  steady.  This file behaves exactly as it always has.\n"
    "     WARP_TRANSIENT 1  transient.  WARP_INTERVAL counts TIME STEPS, and the\n"
    "                       profile is installed by warp_wait_and_load below,\n"
    "                       which blocks.  Needs a COMPILED UDF: the wait uses\n"
    "                       nanosleep(), which the interpreter does not have. */\n"
    "#define WARP_TRANSIENT %d\n"
    "#define WARP_INTERVAL  %-3d  /* time steps per exchange; WARP_TRANSIENT only */\n"
    "#define WARP_POLL_US   20000     /* how often that wait looks, microseconds  */\n"
    "#define WARP_WAIT_MAX  600.0     /* s to wait for CFDWARP before giving up   */\n"
    "\n"
    "#if WARP_COUPLED\n"
    "static int warp_xchg_n = 0;   /* exchange number this file is waiting for */\n"
    "#endif\n"
    "\n"
    "#if WARP_TRANSIENT\n"
    "#include <time.h>\n"
    "/* The whole point of the transient path: give the core back while waiting,\n"
    "   instead of spinning on the directory.  nanosleep rather than usleep only\n"
    "   because it needs no useconds_t; both build warning-free under FLUENT's\n"
    "   Build (checked 2026-09-02, transient-26/probe3). */\n"
    "static void warp_nap(long us)\n"
    "{\n"
    "    struct timespec ts;\n"
    "    ts.tv_sec  = us/1000000L;\n"
    "    ts.tv_nsec = (us%%1000000L)*1000L;\n"
    "    nanosleep(&ts, NULL);\n"
    "}\n"
    "\n"
    "static int warp_there(const char *path)\n"
    "{\n"
    "    FILE *fp;\n"
    "    fp = fopen(path, \"rb\");\n"
    "    if (fp == NULL) return 0;\n"
    "    fclose(fp);\n"
    "    return 1;\n"
    "}\n"
    "#endif\n"
    "\n"
    "/* ---- transient: hold the time step until CFDWARP has answered ------------\n"
    "   In a transient run Execute At End fires once per TIME STEP, AFTER the step\n"
    "   has been solved, so a profile installed there is one whole time step late\n"
    "   and the step just computed used stale inflow data.  Worse, the look is not\n"
    "   a wait: FLUENT marches physical time whether or not CFDWARP has answered,\n"
    "   so the two codes' clocks drift apart silently.\n"
    "\n"
    "   Adjust is the hook that fixes both.  It is called at the START of every\n"
    "   inner iteration, with N_TIME and CURRENT_TIME already advanced to the step\n"
    "   about to be solved (measured, transient-26/probe2), so the first Adjust\n"
    "   call of time step m is the last moment at which the profile for step m can\n"
    "   still be installed.  This one blocks there until CFDWARP's message for\n"
    "   that step is on disk, which is what makes the exchange time accurate and\n"
    "   what stops FLUENT running ahead.\n"
    "\n"
    "   Timing over one window of WARP_INTERVAL time steps, I for short:\n"
    "     start of step m, (m-1)%%I == 0 : this function waits for w2f.<n>.ready\n"
    "                                     and loads it; steps m .. m+I-1 are then\n"
    "                                     solved on exchange n\n"
    "     end of step m+I-1, m%%I == 0   : warp_exchange in UDF_fluent2warp.c\n"
    "                                     publishes f2w.<n> and CFDWARP goes on\n"
    "   Both halves compute the window from N_TIME and WARP_INTERVAL alone, so\n"
    "   they need no shared symbol and cannot disagree about whose turn it is.\n"
    "\n"
    "   SELECT IT under Define -> User-Defined -> Function Hooks -> Adjust.  In a\n"
    "   transient run that selection is not optional: without it nothing installs\n"
    "   the profile, and warp_exchange says so and refuses to answer rather than\n"
    "   feeding CFDWARP a FLUENT state computed from a profile it never read. */\n"
    "DEFINE_ADJUST(warp_wait_and_load, warp_domain)\n"
    "{\n"
    "#if WARP_COUPLED && WARP_TRANSIENT\n"
    "    static int warp_last_time = -1;\n"
    "    static int warp_gaveup = 0;\n"
    "    char path[512], stop[512];\n"
    "    double waited = 0.0;\n"
    "\n"
    "    if (warp_gaveup) return;\n"
    "    /* Adjust runs once per inner iteration; everything below is once per step */\n"
    "    if ((int)N_TIME == warp_last_time) return;\n"
    "    if ((int)N_TIME < 1) return;        /* the call before the march starts */\n"
    "    warp_last_time = (int)N_TIME;\n"
    "    if (((int)N_TIME - 1) %% WARP_INTERVAL != 0) return;\n"
    "\n"
    "    sprintf(path, \"%%s/w2f.%%d.ready\", WARP_XCHG, warp_xchg_n);\n"
    "    sprintf(stop, \"%%s/STOP\", WARP_XCHG);\n"
    "    while (!warp_there(path)) {\n"
    "        if (warp_there(stop)) {\n"
    "            warp_gaveup = 1;\n"
    "            WARP_PRINT(\"\\nwarp2fluent: STOP seen while waiting for exchange %%d;\"\n"
    "                       \" CFDWARP has finished.\\n\", warp_xchg_n);\n"
    "            WARP_PRINT(\"             this zone keeps the last profile it was sent.\\n\");\n"
    "            return;\n"
    "        }\n"
    "        warp_nap(WARP_POLL_US);\n"
    "        waited = waited + WARP_POLL_US*1.0e-6;\n"
    "        if (waited > WARP_WAIT_MAX) {\n"
    "            warp_gaveup = 1;\n"
    "            WARP_PRINT(\"\\nwarp2fluent: gave up after %%.0f s waiting for %%s.\\n\",\n"
    "                       waited, path);\n"
    "            WARP_PRINT(\"             The CFDWARP side is not running, is not writing into\\n\");\n"
    "            WARP_PRINT(\"             %%s, or died. FLUENT keeps marching from here on the\\n\", WARP_XCHG);\n"
    "            WARP_PRINT(\"             last profile it holds, so THIS RUN IS NO LONGER COUPLED.\\n\");\n"
    "            return;\n"
    "        }\n"
    "    }\n"
    "    warp_load();\n"
    "    warp_thread = NULL;\n"
    "    warp_mapok  = 0;\n"
    "    /* Say so in the exchange directory, not just in C.  This file is what\n"
    "       UDF_fluent2warp.c waits for before it answers, and it is the only\n"
    "       thing that distinguishes \"the profile for this window was installed\"\n"
    "       from \"CFDWARP has published something\": the w2f.<n>.ready stamp\n"
    "       appears whether or not this hook is selected, so waiting on that one\n"
    "       would let a run with no Adjust hook answer from a time step solved on\n"
    "       stale data. Zero bytes, so it is whole the instant it exists and\n"
    "       several ranks creating it is harmless. */\n"
    "    sprintf(path, \"%%s/w2f.%%d.installed\", WARP_XCHG, warp_xchg_n);\n"
    "    { FILE *fp; fp = fopen(path, \"wb\"); if (fp) fclose(fp);\n"
    "      else WARP_PRINT(\"warp2fluent: cannot create %%s\\n\", path); }\n"
    "    warp_xchg_n = warp_xchg_n + 1;\n"
    "    WARP_PRINT(\"warp2fluent: exchange %%d loaded from %%s at time step %%d,\"\n"
    "               \" t=%%.6E s, waited %%.2f s\\n\",\n"
    "               warp_xchg_n - 1, WARP_FILE, (int)N_TIME, (double)CURRENT_TIME, waited);\n"
    "#else\n"
    "    /* Compiled either way, for the udf_names.c reason given below, and inert\n"
    "       in a steady run.  It says so once rather than in silence: a hook that\n"
    "       is selected and quietly does nothing is exactly how a coupling looks\n"
    "       alive while it is not. */\n"
    "    static int warp_said_adj = 0;\n"
    "    if (!warp_said_adj) {\n"
    "        warp_said_adj = 1;\n"
    "        WARP_PRINT(\"warp2fluent: warp_wait_and_load is inactive (WARP_TRANSIENT %%d,\"\n"
    "                   \" WARP_COUPLED %%d).\\n\", (int)WARP_TRANSIENT, (int)WARP_COUPLED);\n"
    "        WARP_PRINT(\"             In a steady run warp_reload_at_end installs the profile;\\n\");\n"
    "        WARP_PRINT(\"             regenerate with warp2fluent -transient for a transient one.\\n\");\n"
    "    }\n"
    "#endif\n"
    "}\n"
    "\n",
    1, TRANSIENT, TRANSIENT ? XINTERVAL : 1);
  fprintf(udf,
    "/* WHY THE #if IS INSIDE THIS FUNCTION AND NOT AROUND IT.  Build generates\n"
    "   libudf/src/udf_names.c by scanning these sources, as text and with no\n"
    "   preprocessing, for lines whose first word begins with a DEFINE_ prefix.\n"
    "   Every name found gets an extern declaration and an entry in udf_data[],\n"
    "   so one that sits in the dead half of an #if becomes a symbol that is\n"
    "   declared and never defined.  The library still links, a shared object\n"
    "   being allowed to carry undefined symbols, and Load then fails with\n"
    "       Error: undefined symbol: <name>\n"
    "   after which NOTHING in the library is available, not even the functions\n"
    "   that did compile.  So every DEFINE_ here is unconditional and the\n"
    "   switches live in the bodies. */\n"
    "DEFINE_EXECUTE_AT_END(warp_reload_at_end)\n"
    "{\n"
    "#if WARP_COUPLED && !WARP_TRANSIENT\n"
    "    FILE *fp;\n"
    "    char path[512];\n"
    "\n"
    "    sprintf(path, \"%%s/w2f.%%d.ready\", WARP_XCHG, warp_xchg_n);\n"
    "    fp = fopen(path, \"rb\");        /* fopen rather than stat or access: those */\n"
    "    if (fp == NULL) return;        /* two are not reliably in the interpreter */\n"
    "    fclose(fp);\n"
    "\n"
    "    warp_load();\n"
    "    warp_thread = NULL;\n"
    "    warp_mapok  = 0;\n"
    "    warp_xchg_n = warp_xchg_n + 1;\n"
    "    WARP_PRINT(\"warp2fluent: exchange %%d loaded from %%s\\n\",\n"
    "               warp_xchg_n - 1, WARP_FILE);\n"
    "#else\n"
    "    /* Inactive, and it says so once rather than returning silently, since a\n"
    "       hook that is selected under Function Hooks and quietly does nothing is\n"
    "       exactly how a coupling looks alive while serving one profile for\n"
    "       ever.  Two ways to get here:\n"
    "         WARP_COUPLED 0    no CFDWARP on the other end, nothing to watch for\n"
    "         WARP_TRANSIENT 1  a transient run installs the profile from\n"
    "                           warp_wait_and_load, an Adjust hook, because this\n"
    "                           one runs after the time step has been solved.\n"
    "                           Leaving this hook selected as well is harmless --\n"
    "                           it is this branch -- but the two would otherwise\n"
    "                           share warp_xchg_n and each consume the other's\n"
    "                           exchange, so it is switched off here rather than\n"
    "                           left to the user to deselect. */\n"
    "    static int warp_said_reload = 0;\n"
    "    if (!warp_said_reload) {\n"
    "        warp_said_reload = 1;\n"
    "#if WARP_TRANSIENT\n"
    "        WARP_PRINT(\"warp2fluent: warp_reload_at_end is inactive, WARP_TRANSIENT is 1.\\n\");\n"
    "        WARP_PRINT(\"             Select warp_wait_and_load under Function Hooks -> Adjust;\\n\");\n"
    "        WARP_PRINT(\"             that is what installs the profile in a transient run.\\n\");\n"
    "#else\n"
    "        WARP_PRINT(\"warp2fluent: warp_reload_at_end is inactive, WARP_COUPLED is 0.\\n\");\n"
    "        WARP_PRINT(\"             %%s is then re-read only by warp_load_data.\\n\", WARP_FILE);\n"
    "#endif\n"
    "    }\n"
    "#endif\n"
    "}\n\n");

  /* ---------------- one profile per variable ---------------- */
  for (i = 0; i < numvars; i++) {
    fprintf(udf,
      "/* %s */\n"
      "DEFINE_PROFILE(%s_profile, thread, position)\n"
      "{\n"
      "    face_t f;\n"
      "    int idx;\n"
      "\n"
      "    warp_prepare(thread);\n"
      "    begin_f_loop(f, thread)\n"
      "    {\n"
      "        idx = warp_index(thread, f);\n"
      "        F_PROFILE(f, thread, position) = (idx >= 0 ? warp_%s[idx] : 0.0);\n"
      "    }\n"
      "    end_f_loop(f, thread)\n"
      "}\n\n",
      varnames[i], cnames[i], cnames[i]);
  }

  write_link_sources(udf, varnames, cnames, numvars, numdim);
  fclose(udf);
}


/* The weight is a pure tent, 1 - s, reaching zero one support length away (this
   was -tent, used by every link run).  The old 3e-4 floor that let a far point
   still contribute is gone. */


void find_interpolation_weight(double *x_mesh, double *x_file, double *dx1_file, double *dx2_file, double *dx3_file,
                               int nd, double radiusmax2, double *thisweight)
{
  double distance;
  EXM_mat_t mat1,mat2,mat3,mat1inv;
  long dim;
  distance=0.0;
  for (dim=0; dim<nd; dim++) distance+=sqr(x_mesh[dim]-x_file[dim]);
  *thisweight=0.0;
  if (distance<radiusmax2) {
    EXM_init_matrix(&mat1, nd, nd);
    for (dim=0; dim<nd; dim++){
      mat1.cont[EXM_aim(mat1.glm,dim,0)]=dx1_file[dim];
      mat1.cont[EXM_aim(mat1.glm,dim,1)]=dx2_file[dim];
      if (nd>2) mat1.cont[EXM_aim(mat1.glm,dim,2)]=dx3_file[dim];
    }
    EXM_init_matrix(&mat1inv, nd, nd);
  
    EXM_invert_matrix_analytical(mat1, &mat1inv);
    EXM_init_matrix(&mat2, nd, 1);
    for (dim=0; dim<nd; dim++){
      mat2.cont[EXM_aim(mat2.glm,dim,0)]=x_mesh[dim]-x_file[dim];
    }
    EXM_init_matrix(&mat3, nd, 1);
    EXM_multiply_matrices(mat1inv, mat2, &mat3);
    *thisweight=0.0;
    for (dim=0; dim<nd; dim++) *thisweight+=fabs(pow(fabs(mat3.cont[EXM_aim(mat3.glm,dim,0)]),3.0));
    *thisweight=fabs(pow(*thisweight,1.0/3.0));
    *thisweight=max(0.0,1.0-(*thisweight));
    EXM_free_matrix(&mat1);
    EXM_free_matrix(&mat1inv);
    EXM_free_matrix(&mat2);
    EXM_free_matrix(&mat3);
  }
}



static void write_exact_read_head(FILE *udf, char **varnames, long numvars, long numdim, long numspec) {
  long cnt, l, dim, e, fidx;
  double bmin[3], bmax[3], sp, d2, d2min, spmax;
  char flname[64];
  fprintf(udf, "/* the %ld CFDWARP read nodes of -ri %s, x[WARP_ND] each */\n", RN_N, RIFILE);
  fprintf(udf, "#define WARP_NREAD %ld\n", RN_N);
  fprintf(udf, "static const double warp_rnode[%ld] = {\n", RN_N*numdim);
  for (l = 0; l < RN_N; l++) {
    fprintf(udf, " ");
    for (dim = 0; dim < numdim; dim++)
      fprintf(udf, " %.15e%s", RN_X[l*numdim+dim], (l == RN_N-1 && dim == numdim-1) ? "" : ",");
    fprintf(udf, "\n");
  }
  fprintf(udf, "};\n");
  /* bounding box of the read nodes, and a search pad of 3 node spacings */
  spmax = 0.0;
  for (dim = 0; dim < numdim; dim++) { bmin[dim] = 1e300; bmax[dim] = -1e300; }
  for (l = 0; l < RN_N; l++) {
    for (dim = 0; dim < numdim; dim++) {
      if (RN_X[l*numdim+dim] < bmin[dim]) bmin[dim] = RN_X[l*numdim+dim];
      if (RN_X[l*numdim+dim] > bmax[dim]) bmax[dim] = RN_X[l*numdim+dim];
    }
    d2min = 1e300;
    for (e = 0; e < RN_N; e++) {
      if (e == l) continue;
      d2 = 0.0;
      for (dim = 0; dim < numdim; dim++) d2 += sqr(RN_X[l*numdim+dim]-RN_X[e*numdim+dim]);
      if (d2 < d2min) d2min = d2;
    }
    if (d2min < 1e300 && sqrt(d2min) > spmax) spmax = sqrt(d2min);
  }
  sp = (spmax > 0.0) ? 3.0*spmax : 1.0;
  fprintf(udf, "#define WARP_RPAD  %.8E   /* m: cells farther than this from a read node are not looked at */\n", sp);
  fprintf(udf, "static const double warp_rbox[%ld] = {", 2*numdim);
  for (dim = 0; dim < numdim; dim++) fprintf(udf, " %.15e,", bmin[dim]);
  for (dim = 0; dim < numdim; dim++) fprintf(udf, " %.15e%s", bmax[dim], dim == numdim-1 ? "" : ",");
  fprintf(udf, " };   /* min then max */\n\n");

  /* the cell values the gradient is fitted to: the same accessors as warp_fill_record */
  fprintf(udf,
    "/* The record variables of cell c that have a FLUENT field behind them, as\n"
    "   warp_fill_record takes them; warp_gmask marks those the gradient applies to. */\n"
    "static void warp_cell_vals(double *v, cell_t c, Thread *t)\n"
    "{\n");
  {
    int *mask = (int *)calloc(numvars > 0 ? numvars : 1, sizeof(int));
    for (cnt = 0; cnt < numvars; cnt++) {
      if (strcmp(varnames[cnt], "V[0]") == 0)      { fprintf(udf, "  v[%2ld] = C_U(c, t);\n", cnt); mask[cnt] = 1; }
      else if (strcmp(varnames[cnt], "V[1]") == 0) { fprintf(udf, "  v[%2ld] = C_V(c, t);\n", cnt); mask[cnt] = 1; }
      else if (strcmp(varnames[cnt], "V[2]") == 0) { fprintf(udf, "  v[%2ld] = C_W(c, t);\n", cnt); mask[cnt] = 1; }
      else if (strcmp(varnames[cnt], "P") == 0)    { fprintf(udf, "  v[%2ld] = C_P(c, t) + warp_Pop;\n", cnt); mask[cnt] = 1; }
      else if (strcmp(varnames[cnt], "T") == 0)    { fprintf(udf, "  v[%2ld] = C_T(c, t);\n", cnt); mask[cnt] = 1; }
      else if (strncmp(varnames[cnt], "w_", 2) == 0 && numspec > 1 && FLSPEC_NFL > 1) {
        e = fluent_species_entry(varnames[cnt]);
        fidx = fluent_species_index(varnames[cnt], flname, (long)sizeof(flname));
        if (e >= 0 && FLS_FIXED[e]) fprintf(udf, "  v[%2ld] = 0.0;   /* %s fixed */\n", cnt, varnames[cnt]);
        else { fprintf(udf, "  v[%2ld] = C_YI(c, t, %ld);   /* %s */\n", cnt, fidx, varnames[cnt]); mask[cnt] = 1; }
      }
      else fprintf(udf, "  v[%2ld] = 0.0;   /* %s: sent at the cell value */\n", cnt, varnames[cnt]);
    }
    fprintf(udf, "}\nstatic const int warp_gmask[WARP_NUMVARS] = {");
    for (cnt = 0; cnt < numvars; cnt++) fprintf(udf, " %d%s", mask[cnt], cnt == numvars-1 ? "" : ",");
    fprintf(udf, " };\n\n");
    free(mask);
  }
  fputs(
    "/* ---- exact read: warp2fluent -ri (t=2022 post 180, exact-77) --------------\n"
    "   Every record goes out AT one of CFDWARP's read nodes (warp_rnode), not at a\n"
    "   cell centroid.  Its value is that of the FLUENT fluid cell holding the node,\n"
    "   plus that cell's gradient times the offset from its centroid to the node.\n"
    "   The gradient is a least-squares fit (weights 1/d^2) over the cell's face\n"
    "   neighbours and theirs, fluid cells only and link cells left out, so it is\n"
    "   FLUENT's solution alone and it is exact for a linear field.  CFDWARP then\n"
    "   finds one record on each read node (weight 1, its neighbours 3e-4) and\n"
    "   copies it, instead of averaging cell centres a fraction of a cell away.\n"
    "   Variables other than velocity, P, T and the species (k, psi, UDS, EMField)\n"
    "   are sent at the cell value, without the gradient. */\n"
    "#define WARP_SMAX 64\n"
    "static const double *warp_xr = NULL;   /* the read node, set around warp_fill_record */\n"
    "static int warp_nsing = 0;             /* fits with too few neighbours: cell value   */\n"
    "\n"
    "static void warp_reconstruct(double *r, cell_t c, Thread *t, const double *xr)\n"
    "{\n"
    "  cell_t sc[WARP_SMAX], cn;\n"
    "  Thread *st[WARP_SMAX], *tn, *tf;\n"
    "  face_t f;\n"
    "  int ns, first, last, ring, a, b, n, k, dim, dup, ok;\n"
    "  real xa[ND_ND], x0[ND_ND];\n"
    "  double v0[WARP_NUMVARS], va[WARP_NUMVARS], dx[3], w, d2, det, tr, g[3];\n"
    "  double M[3][3], Mi[3][3], B[WARP_NUMVARS][3];\n"
    "\n"
    "  sc[0] = c; st[0] = t; ns = 1; first = 0; last = 1;\n"
    "  for (ring = 0; ring < 2; ring++) {\n"
    "    for (a = first; a < last; a++) {\n"
    "#if PARALLEL\n"
    "      /* an exterior cell is a copy; the cells beyond it are not on this rank */\n"
    "      if (a > 0 && C_PART(sc[a], st[a]) != myid) continue;\n"
    "#endif\n"
    "      c_face_loop(sc[a], st[a], n) {\n"
    "        f  = C_FACE(sc[a], st[a], n);\n"
    "        tf = C_FACE_THREAD(sc[a], st[a], n);\n"
    "        if (BOUNDARY_FACE_THREAD_P(tf) || THREAD_T1(tf) == NULL) continue;\n"
    "        if (F_C0(f, tf) == sc[a] && THREAD_T0(tf) == st[a]) { cn = F_C1(f, tf); tn = THREAD_T1(tf); }\n"
    "        else { cn = F_C0(f, tf); tn = THREAD_T0(tf); }\n"
    "        if (tn == NULL || !FLUID_THREAD_P(tn) || THREAD_ID(tn) == WARP_LINK_ZONE) continue;\n"
    "        dup = 0;\n"
    "        for (b = 0; b < ns; b++) if (sc[b] == cn && st[b] == tn) { dup = 1; break; }\n"
    "        if (!dup && ns < WARP_SMAX) { sc[ns] = cn; st[ns] = tn; ns++; }\n"
    "      }\n"
    "    }\n"
    "    first = last; last = ns;\n"
    "  }\n"
    "\n"
    "  C_CENTROID(x0, c, t);\n"
    "  warp_cell_vals(v0, c, t);\n"
    "  for (a = 0; a < 3; a++) { g[a] = 0.0; for (b = 0; b < 3; b++) { M[a][b] = 0.0; Mi[a][b] = 0.0; } }\n"
    "  for (k = 0; k < WARP_NUMVARS; k++) for (a = 0; a < 3; a++) B[k][a] = 0.0;\n"
    "  for (a = 1; a < ns; a++) {\n"
    "    C_CENTROID(xa, sc[a], st[a]);\n"
    "    warp_cell_vals(va, sc[a], st[a]);\n"
    "    d2 = 0.0;\n"
    "    for (dim = 0; dim < 3; dim++) dx[dim] = 0.0;\n"
    "    for (dim = 0; dim < WARP_ND; dim++) { dx[dim] = (double)xa[dim] - (double)x0[dim]; d2 += dx[dim]*dx[dim]; }\n"
    "    if (!(d2 > 0.0)) continue;\n"
    "    w = 1.0/d2;\n"
    "    for (dim = 0; dim < WARP_ND; dim++) for (b = 0; b < WARP_ND; b++) M[dim][b] += w*dx[dim]*dx[b];\n"
    "    for (k = 0; k < WARP_NUMVARS; k++)\n"
    "      if (warp_gmask[k]) for (dim = 0; dim < WARP_ND; dim++) B[k][dim] += w*dx[dim]*(va[k] - v0[k]);\n"
    "  }\n"
    "  ok = 0;\n"
    "#if WARP_ND == 2\n"
    "  det = M[0][0]*M[1][1] - M[0][1]*M[1][0];\n"
    "  tr  = M[0][0] + M[1][1];\n"
    "  if (ns >= 3 && fabs(det) > 1.0e-6*tr*tr) {\n"
    "    Mi[0][0] =  M[1][1]/det; Mi[0][1] = -M[0][1]/det;\n"
    "    Mi[1][0] = -M[1][0]/det; Mi[1][1] =  M[0][0]/det;\n"
    "    ok = 1;\n"
    "  }\n"
    "#else\n"
    "  det = M[0][0]*(M[1][1]*M[2][2]-M[1][2]*M[2][1]) - M[0][1]*(M[1][0]*M[2][2]-M[1][2]*M[2][0])\n"
    "      + M[0][2]*(M[1][0]*M[2][1]-M[1][1]*M[2][0]);\n"
    "  tr  = M[0][0] + M[1][1] + M[2][2];\n"
    "  if (ns >= 4 && fabs(det) > 1.0e-6*tr*tr*tr) {\n"
    "    Mi[0][0] = (M[1][1]*M[2][2]-M[1][2]*M[2][1])/det;\n"
    "    Mi[0][1] = (M[0][2]*M[2][1]-M[0][1]*M[2][2])/det;\n"
    "    Mi[0][2] = (M[0][1]*M[1][2]-M[0][2]*M[1][1])/det;\n"
    "    Mi[1][0] = (M[1][2]*M[2][0]-M[1][0]*M[2][2])/det;\n"
    "    Mi[1][1] = (M[0][0]*M[2][2]-M[0][2]*M[2][0])/det;\n"
    "    Mi[1][2] = (M[0][2]*M[1][0]-M[0][0]*M[1][2])/det;\n"
    "    Mi[2][0] = (M[1][0]*M[2][1]-M[1][1]*M[2][0])/det;\n"
    "    Mi[2][1] = (M[0][1]*M[2][0]-M[0][0]*M[2][1])/det;\n"
    "    Mi[2][2] = (M[0][0]*M[1][1]-M[0][1]*M[1][0])/det;\n"
    "    ok = 1;\n"
    "  }\n"
    "#endif\n"
    "  if (!ok) warp_nsing = warp_nsing + 1;\n"
    "  else {\n"
    "    for (k = 0; k < WARP_NUMVARS; k++) {\n"
    "      if (!warp_gmask[k]) continue;\n"
    "      for (a = 0; a < WARP_ND; a++) {\n"
    "        g[a] = 0.0;\n"
    "        for (b = 0; b < WARP_ND; b++) g[a] += Mi[a][b]*B[k][b];\n"
    "      }\n"
    "      for (a = 0; a < WARP_ND; a++) r[k] += g[a]*(xr[a] - (double)x0[a]);\n"
    "    }\n"
    "  }\n"
    "  for (dim = 0; dim < WARP_ND; dim++) r[WARP_NUMVARS + dim] = xr[dim];\n"
    "}\n"
    "\n"
    "\n", udf);
}

/* Write the FLUENT-side UDF that produces a CFDWARP interpolation file */
/* Mean distance from a point of the set to its nearest other point */
static double mesh_mean_spacing(const double *x, long n, long nd) {
  long l, m, dim;
  double d2, d2min, sum;
  if (n < 2) return 0.0;
  sum = 0.0;
  for (l = 0; l < n; l++) {
    d2min = -1.0;
    for (m = 0; m < n; m++) {
      if (m == l) continue;
      d2 = 0.0;
      for (dim = 0; dim < nd; dim++) d2 += sqr(x[l*nd+dim] - x[m*nd+dim]);
      if (d2min < 0.0 || d2 < d2min) d2min = d2;
    }
    sum += sqrt(d2min);
  }
  return sum/(double)n;
}


/* One line of warp_fill_record() for variable idx (its column in UDF.c's list,
   fluid then EMField) of kind XK_K, XK_PSI or XK_UDS: FLUENT's value when
   FLUENT solves it in that zone, the fallback otherwise.  slot is the record
   element, e.g. "r[ 5]". */
static void write_extra_fill(FILE *udf, long idx, const char *name, const char *slot) {
  long j, l;
  char fb[128], fbwhat[160];
  for (j = 0, l = 0; l < idx; l++) if (XKIND[l] != XK_DEFAULT) j++;
  if (strcmp(name, "Tv") == 0 || strcmp(name, "Te") == 0) {
    snprintf(fb, sizeof(fb), "C_T(c, t)");
    snprintf(fbwhat, sizeof(fbwhat), "as FLUENT's T: FLUENT solves no %s here", name);
  } else {
    snprintf(fb, sizeof(fb), "warp_own(%ld, c, t)", idx);
    snprintf(fbwhat, sizeof(fbwhat), "as CFDWARP's own value: FLUENT solves no %s here", name);
  }
  if (XKIND[idx] == XK_K || XKIND[idx] == XK_PSI)
    fprintf(udf,
      "  if (NNULLP(THREAD_STORAGE(t, %s))) { %s = %s(c, t); warp_xsay(%ld, 1, \"%s\", \"from FLUENT's %s\"); }\n"
      "  else { %s = %s; warp_xsay(%ld, 2, \"%s\", \"%s\"); }\n",
      xturb_sv(XKIND[idx]), slot, xturb_acc(XKIND[idx]), j, name, xturb_acc(XKIND[idx]),
      slot, fb, j, name, fbwhat);
  else if (XUDS[idx] >= 0)
    fprintf(udf,
      "  if (N_UDS > %ld && NNULLP(THREAD_STORAGE(t, SV_UDS_I(%ld)))) { %s = C_UDSI(c, t, %ld); warp_xsay(%ld, 1, \"%s\", \"from FLUENT's User Scalar %ld\"); }\n"
      "  else { %s = %s; warp_xsay(%ld, 2, \"%s\", \"%s\"); }\n",
      XUDS[idx], XUDS[idx], slot, XUDS[idx], j, name, XUDS[idx],
      slot, fb, j, name, fbwhat);
  else
    fprintf(udf,
      "  %s = %s; warp_xsay(%ld, 2, \"%s\", \"%s (no UDS given by -uds)\");\n",
      slot, fb, j, name, fbwhat);
}

static void write_fluent2warp_udf_file(const char *udf_filename, const char *vars_fluid_str,
                                       char **varnames, long numvars, long numdim, long numspec,
                                       double xstation, double *dx1mean, double *dx2mean,
                                       double *dx3mean,
                                       long nf, long windowis, long windowie, long iter,
                                       double effiter_U, double effiter_R, double CFL,
                                       double dxwarp, double dxfluent, long numfaces,
                                       char **emfnames, long numemf, const char *vars_emfield_str,
                                       long nfe, double Lc, double effU_emf, double effR_emf) {
  FILE *udf;
  long cnt, reclen, fidx, e;
  double hmax, dxscale, wfixed;
  char flname[64];

  udf = fopen(udf_filename, "w");
  if (!udf) {
    fprintf(stderr, "Could not open %s for writing\n", udf_filename);
    return;
  }
  /* vars, then x, dx1, dx2 [, dx3], then the EMField variables if any */
  reclen = numvars + (numdim + 1) * numdim + numemf;
  hmax = 0.0;
  for (cnt = 0; cnt < numdim; cnt++)
    hmax = max(hmax, fabs(dx1mean[cnt]) + fabs(dx2mean[cnt]) + fabs(dx3mean[cnt]));
  dxscale = 1.0;
  if (hmax > 0.0 && dxwarp > 0.0) dxscale = 0.5*dxwarp/hmax;

  fprintf(udf,
    "/* -------------------------------------------------------------------------\n"
    "   FLUENT UDF generated by CFDWARP tools/warp2fluent.c -- do not edit by hand,\n"
    "   it is rewritten every time warp2fluent runs.\n"
    "\n"
    "   It writes a CFDWARP interpolation file from FLUENT's FIRST SOLVED CELLS,\n"
    "   the fluid cells that share a face with the link zone WARP_LINK_ZONE, to be\n"
    "   read back on the CFDWARP side with\n"
    "       ReadInterpolationFileZone(\"%s\", is,js, ie,je);\n"
    "   inside Cycle(), on the CFDWARP node plane those cells are centred on. The\n"
    "   record layout and the vars_fluid string below were taken from the CFDWARP\n"
    "   interpolation file this tool just read, so they match that run by\n"
    "   construction. Regenerate this file whenever the CFDWARP species list, the\n"
    "   number of dimensions or the fluid module changes.\n"
    "\n"
    "   NOTHING IS LEFT TO EDIT IN THIS FILE: everything case-specific came from\n"
    "   the warp2fluent command line.\n"
    "\n"
    "   HOW TO LOAD IT.  Compile it together with UDF.c (the two do not refer to\n"
    "   each other's symbols).  Under Function Hooks -> Execute At End select BOTH\n"
    "   warp_exchange (this file) and warp_reload_at_end (UDF.c); with\n"
    "   WARP_COUPLED 0 select write_cfdwarp_interpolation_file instead.\n"
    "%s"
    "   ------------------------------------------------------------------------- */\n"
    "\n"
    "#include \"udf.h\"\n"
    "#include <stdlib.h>   /* qsort, bsearch, realloc: the link-layer vertex set */\n"
    "#include <stdint.h>   /* uintptr_t */\n"
    "\n"
    "/* ===================== SETTINGS ========================================== */\n"
    "#define WARP_LINK_ZONE %-3d                /* FLUENT cell zone ID of the link layer */\n"
    "#define WARP_INTERVAL  %-3d                /* FLUENT %s per exchange */\n"
    "#define WARP_FILENAME  \"%s\"\n"
    "\n"
    "/* Steady or transient FLUENT run (warp2fluent -transient).  FLUENT calls\n"
    "   DEFINE_EXECUTE_AT_END once per ITERATION when the solver is steady and once\n"
    "   per TIME STEP when it is transient, and nothing in the API says which is\n"
    "   happening, so it is baked in here and into UDF.c.\n"
    "     WARP_TRANSIENT 0  count iterations, look once per iteration, never wait\n"
    "     WARP_TRANSIENT 1  count time steps; the profile is installed by\n"
    "                       warp_wait_and_load in UDF.c, an Adjust hook that\n"
    "                       BLOCKS at the start of the time step, so FLUENT and\n"
    "                       CFDWARP advance one window at a time together.\n"
    "                       Select that hook under Function Hooks -> Adjust; this\n"
    "                       file refuses to answer without it. */\n"
    "#define WARP_TRANSIENT %d\n"
    "\n"
    "/* Rendezvous with a CFDWARP run going on at the same time.\n"
    "     WARP_COUPLED 0  one-way, set by hand here and in UDF.c: write WARP_FILENAME every\n"
    "                     WARP_INTERVAL %s and never wait for anybody.\n"
    "     WARP_COUPLED 1  take turns with CFDWARP through the directory below. */\n"
    "#define WARP_COUPLED   %d\n"
    "#define WARP_XCHG      \"xchg\"\n"
    "\n"
    "/* Where the messages of this file go: Message for a compiled UDF and any\n"
    "   parallel run, printf for an interpreted serial one, warp_noop for none. */\n"
    "#define WARP_PRINT printf\n"
    "\n"
    "/* 1 publishes every file by writing a temporary name and rename()ing it, so\n"
    "   the payload appears whole or not at all.  0 writes it under its final name,\n"
    "   for the interpreter only, whose C library has no rename(). */\n"
    "#define WARP_USE_RENAME 1\n"
    "/* ========================================================================= */\n"
    "\n"
    "/* Old-style empty parameter list on purpose: it takes whatever WARP_PRINT is\n"
    "   called with and discards it. Unused unless WARP_PRINT is set to it. A name\n"
    "   of its own so that this file and UDF.c can be compiled together. */\n"
    "void warp_noop_f2w() { }\n"
    "\n",
    "fluent2warp.interpolation",
    TRANSIENT ?
      "\n   THIS IS THE TRANSIENT BUILD (warp2fluent -transient).  A third hook has\n"
      "   to be selected as well: warp_wait_and_load from UDF.c, under Function\n"
      "   Hooks -> Adjust.  In a transient run Execute At End fires once per TIME\n"
      "   STEP, after the step has been solved, so it is too late to install the\n"
      "   CFDWARP state there; the Adjust hook installs it at the start of the\n"
      "   step and blocks until CFDWARP has sent it.  Both generated files must\n"
      "   be COMPILED, not interpreted: that wait uses nanosleep().\n"
      : "",
    LINKZONE, XINTERVAL,
    TRANSIENT ? "time steps" : "iterations",
    "fluent2warp.interpolation", TRANSIENT,
    TRANSIENT ? "time steps" : "iterations", 1);

  fprintf(udf,
    "#define WARP_NUMVARS   %ld    /* doubles per record, variables part          */\n"
    "#define WARP_ND        %ld    /* CFDWARP number of dimensions                */\n"
    "#define WARP_NS        %ld    /* CFDWARP number of species                   */\n"
    "#define WARP_RECLEN    %ld    /* WARP_NUMVARS + (WARP_ND+1)*WARP_ND          */\n"
    "#define WARP_MAXFACES  %ld    /* records held: link cells in -m, x8          */\n"
    "\n"
    "/* x of the CFDWARP plane the -ii file was written from, which is where the\n"
    "   link-cell centres sit.  Printed in the banner only: every record carries\n"
    "   the centroid of its own cell. */\n"
    "#define WARP_XWRITE    %.8E\n"
    "\n"
    "/* dx1, dx2 [, dx3] are the support of the weight CFDWARP gives this file's\n"
    "   points.  read_data_file_interpolation_zone() forms w = max(1e-16, max(3e-4\n"
    "   - 1e-5 s, 1 - s)) with s the offset from the node measured in units of\n"
    "   [dx1 dx2 dx3], and only looks at points closer than\n"
    "   sqrt(1.1 sum_dim (|dx1|+|dx2|+|dx3|)^2).  warp_set_local_support() below\n"
    "   rewrites them for every record from the local spacing of the cells; the\n"
    "   constants here are only the fallback for a sweep of fewer than 3 cells.\n"
    "   They are the CFDWARP cell size scaled to sit between half the FLUENT\n"
    "   spacing, %.3E m, and the CFDWARP spacing, %.3E m.%s */\n"
    "#define WARP_DXSCALE   %.8E\n",
    numvars, numdim, numspec, reclen, max(8*numfaces+16, RN_N+16), xstation, 0.5*dxfluent, dxwarp,
    (0.5*dxfluent < 0.5*dxwarp) ? "" :
      "\n   WARNING: the FLUENT link layer is not finer than the CFDWARP plane.",
    dxscale);
  if (numemf > 0)
    fprintf(udf,
      "\n"
      "/* The EMField variables (%s) ride at the END of each record, after its\n"
      "   geometry, so WARP_RECLEN above is WARP_NUMVARS + (WARP_ND+1)*WARP_ND +\n"
      "   WARP_NEMF.  warp_write_file() writes them as CFDWARP's second, EMField\n"
      "   section, with the same points and supports as the fluid one, and only if\n"
      "   FLUENT solves at least one of them (WARP_EMF_ON); otherwise it writes\n"
      "   vars_emfield=\"NONE\" and CFDWARP's zone read leaves its EMField alone. */\n"
      "#define WARP_NEMF      %ld\n"
      "#define WARP_IEMF      (WARP_NUMVARS + (WARP_ND+1)*WARP_ND)\n"
      "#define WARP_NFE       %ld    /* nfe, Lc and the effiter_*_emfield of the -ii file:   */\n"
      "#define WARP_LC        %.8E   /* CFDWARP's zone read takes the last two over */\n"
      "#define WARP_EFFU_EMF  %.8E\n"
      "#define WARP_EFFR_EMF  %.8E\n",
      vars_emfield_str, numemf, nfe, Lc, effU_emf, effR_emf);
  for (cnt = 0; cnt < numdim; cnt++)
    fprintf(udf, "#define WARP_DX1_%ld    %.8E   /* %.8E * WARP_DXSCALE */\n",
            cnt, dx1mean[cnt]*dxscale, dx1mean[cnt]);
  for (cnt = 0; cnt < numdim; cnt++)
    fprintf(udf, "#define WARP_DX2_%ld    %.8E   /* %.8E * WARP_DXSCALE */\n",
            cnt, dx2mean[cnt]*dxscale, dx2mean[cnt]);
  /* dx3 exists only in 3D.  Left at zero it makes the matrix [dx1 dx2 dx3] that
     find_interpolation_weight() inverts singular, and the CFDWARP side stops on
     a zero determinant at the first zone read. */
  if (numdim > 2)
    for (cnt = 0; cnt < numdim; cnt++)
      fprintf(udf, "#define WARP_DX3_%ld    %.8E   /* %.8E * WARP_DXSCALE */\n",
              cnt, dx3mean[cnt]*dxscale, dx3mean[cnt]);

  /* Unit vectors of the support directions */
  {
    double n1, n2;
    n1 = 0.0; n2 = 0.0;
    for (cnt = 0; cnt < numdim; cnt++) { n1 += sqr(dx1mean[cnt]); n2 += sqr(dx2mean[cnt]); }
    n1 = sqrt(n1); n2 = sqrt(n2);
    for (cnt = 0; cnt < numdim; cnt++)
      fprintf(udf, "#define WARP_DX1U_%ld   %.8E\n", cnt,
              (n1 > 0.0) ? dx1mean[cnt]/n1 : (cnt == 0 ? 1.0 : 0.0));
    for (cnt = 0; cnt < numdim; cnt++)
      fprintf(udf, "#define WARP_DX2U_%ld   %.8E\n", cnt,
              (n2 > 0.0) ? dx2mean[cnt]/n2 : (cnt == 1 ? 1.0 : 0.0));
    if (numdim > 2) {
      double n3 = 0.0;
      for (cnt = 0; cnt < numdim; cnt++) n3 += sqr(dx3mean[cnt]);
      n3 = sqrt(n3);
      for (cnt = 0; cnt < numdim; cnt++)
        fprintf(udf, "#define WARP_DX3U_%ld   %.8E\n", cnt,
                (n3 > 0.0) ? dx3mean[cnt]/n3 : (cnt == 2 ? 1.0 : 0.0));
      fprintf(udf, "#define WARP_DX1U      WARP_DX1U_0, WARP_DX1U_1, WARP_DX1U_2\n");
      fprintf(udf, "#define WARP_DX2U      WARP_DX2U_0, WARP_DX2U_1, WARP_DX2U_2\n");
      fprintf(udf, "#define WARP_DX3U      WARP_DX3U_0, WARP_DX3U_1, WARP_DX3U_2\n");
    } else {
      fprintf(udf, "#define WARP_DX1U      WARP_DX1U_0, WARP_DX1U_1\n");
      fprintf(udf, "#define WARP_DX2U      WARP_DX2U_0, WARP_DX2U_1\n");
    }
  }

  /* The CFDWARP nodes of the -ii file with the directions of their own grid lines
     (t=2022 post 163).  warp_set_local_support() orients the support of each
     record along the grid lines of the CFDWARP node nearest to it, so that an
     interface that is not a plane -- a staircase, a curve following a wall, a
     curvilinear CFDWARP grid -- gets the right directions everywhere instead of
     their average over the interface. */
  {
    long l, dd;
    double nrm;
    fprintf(udf,
      "\n/* The %ld CFDWARP nodes of the -ii file: x[WARP_ND], then the unit vectors\n"
      "   along its i, j [, k] grid lines there (dx1, dx2 [, dx3] of the file,\n"
      "   normalised).  warp_set_local_support() takes the directions of the\n"
      "   support of each record from the nearest of these nodes. */\n"
      "#define WARP_NSEED     %ld\n"
      "#define WARP_SEEDLEN   (WARP_ND*(WARP_ND+1))\n"
      "static const double warp_seed[%ld] = {\n",
      WSEED_N, WSEED_N, WSEED_N > 0 ? WSEED_N*numdim*(numdim+1) : 1);
    if (WSEED_N == 0) fprintf(udf, "  0.0\n");
    for (l = 0; l < WSEED_N; l++) {
      const double *s = &WSEED[l*numdim*(numdim+1)];
      fprintf(udf, " ");
      for (dd = 0; dd < numdim; dd++) fprintf(udf, " %.10e,", s[dd]);
      for (cnt = 1; cnt <= numdim; cnt++) {
        nrm = 0.0;
        for (dd = 0; dd < numdim; dd++) nrm += sqr(s[cnt*numdim+dd]);
        nrm = sqrt(nrm);
        for (dd = 0; dd < numdim; dd++)
          fprintf(udf, " %.10e%s", nrm > 0.0 ? s[cnt*numdim+dd]/nrm : (dd == cnt-1 ? 1.0 : 0.0),
                  (l == WSEED_N-1 && cnt == numdim && dd == numdim-1) ? "" : ",");
      }
      fprintf(udf, "\n");
    }
    fprintf(udf, "};\n");
  }

  /* Same stamp UDF.c carries */
  {
    char gendir[PATH_MAX + 1];
    char gentime[64];
    time_t now;
    struct tm *lt;
    if (getcwd(gendir, PATH_MAX) == NULL) strcpy(gendir, "unknown");
    now = time(NULL);
    lt = localtime(&now);
    if (lt == NULL || strftime(gentime, sizeof(gentime), "%Y-%m-%d %H:%M:%S", lt) == 0)
      strcpy(gentime, "unknown");
    fprintf(udf, "\n/* Where and when this file was generated.  Printed once, by the first\n"
                 "   exchange it writes, so that the FLUENT console names the UDF actually\n"
                 "   running rather than the one you last regenerated. */\n");
    fprintf(udf, "#define WARP_F2W_GEN_DIR  \"%s\"\n", gendir);
    fprintf(udf, "#define WARP_F2W_GEN_TIME \"%s\"\n", gentime);
  }

  /* index of P, of T and of the first species inside a record, needed by the
     validation code emitted below.  -1 means the variable is not in vars_fluid. */
  {
    long iP = -1, iT = -1, iw = -1, nw = 0;
    for (cnt = 0; cnt < numvars; cnt++) {
      if (strcmp(varnames[cnt], "P") == 0) iP = cnt;
      else if (strcmp(varnames[cnt], "T") == 0) iT = cnt;
      else if (strncmp(varnames[cnt], "w_", 2) == 0) { if (iw < 0) iw = cnt; nw++; }
    }
    fprintf(udf,
      "\n"
      "/* ---- what a usable record has to look like ------------------------------\n"
      "   Refused, so that NOTHING is sent: any non-finite value, T below WARP_TMIN,\n"
      "   absolute P below WARP_PMIN, species fractions summing to less than\n"
      "   WARP_WSUMMIN.  A record with no species in it would reach CFDWARP as 0/0\n"
      "   and die far from here, in _T_from_w_h, naming neither file nor species.\n"
      "\n"
      "   Then, for a record that passed, every species fraction is raised to at\n"
      "   least WARP_WFLOOR and the fractions are renormalised.  A single fraction\n"
      "   of exactly 0 is otherwise legal here and fatal in CFDWARP, whose\n"
      "   positivity-preserving scheme stops on it with \"Init variable #k must be\n"
      "   set to a positive value\" (super-41's pff1, t=2022 post 88).  The floor\n"
      "   cannot invent a composition: a record whose species sum to nothing is\n"
      "   refused by the sum check first.  How many fractions were raised is\n"
      "   printed on every exchange. */\n"
      "#define WARP_TMIN      1.0e-03   /* K,  below this it is not a temperature */\n"
      "#define WARP_PMIN      1.0e-03   /* Pa, absolute, after adding warp_Pop    */\n"
      "#define WARP_WSUMMIN   1.0e-06   /* below this the fractions carry nothing */\n"
      "#define WARP_WSUMTOL   1.0e-03   /* |sum-1| tolerated without a warning    */\n"
      "#define WARP_WFLOOR    1.0e-30   /* smallest species fraction sent         */\n"
      "#define WARP_BIG       1.0e+300  /* NaN compares false against both ends   */\n"
      "\n"
      "#define WARP_IP        %ld    /* index of P in a record, -1 if absent  */\n"
      "#define WARP_IT        %ld    /* index of T                            */\n"
      "#define WARP_IW        %ld    /* index of the first species fraction   */\n"
      "#define WARP_NW        %ld    /* how many species fractions there are  */\n"
      "\n"
      "static double warp_buf[WARP_MAXFACES * WARP_RECLEN];\n"
      "static int    warp_nrec = 0;\n"
      "static int    warp_nbad = 0;    /* records refused in this sweep          */\n"
      "static int    warp_nover = 0;   /* cells found past WARP_MAXFACES         */\n"
      "static int    warp_nwarn = 0;   /* records renormalised in this sweep     */\n"
      "static int    warp_nfloor = 0;  /* species fractions raised to WARP_WFLOOR */\n"
      "static char   warp_why[256];    /* why the first refused one was refused  */\n"
      "static int    warp_stamped = 0; /* generation banner printed once yet?     */\n"
      "static double warp_Pop  = 0.0;   /* FLUENT operating pressure, added to C_P */\n"
      "static const double warp_dx1u[WARP_ND] = { WARP_DX1U };\n"
      "static const double warp_dx2u[WARP_ND] = { WARP_DX2U };\n"
      "#if WARP_ND > 2\n"
      "static const double warp_dx3u[WARP_ND] = { WARP_DX3U };\n"
      "#endif\n"
      "static int    warp_dx_reported = 0;  /* the support banner, printed once    */\n"
      "\n"
      "/* isnan() and isfinite() are not reliably available to the interpreter.  NaN\n"
      "   compares false against everything, so this one test catches NaN and both\n"
      "   infinities. */\n"
      "static int warp_finite(double v)\n"
      "{\n"
      "  if (v > -WARP_BIG && v < WARP_BIG) return 1;\n"
      "  return 0;\n"
      "}\n"
      "\n", iP, iT, iw, nw);
  }
  fprintf(udf,
    "/* CFDWARP reads the variables in exactly this order, and takes the names from\n"
    "   the vars_fluid string in the header. Do not reorder either one alone.\n");
  for (cnt = 0; cnt < numvars; cnt++)
    fprintf(udf, "     %2ld  %s\n", cnt, varnames[cnt]);
  fprintf(udf, "*/\n\n");

  fprintf(udf,
    "/* The vertices of the link layer, as a sorted array of node pointers, rebuilt\n"
    "   before every sweep by warp_mark_link_nodes().  A cell that touches the link\n"
    "   layer only at a vertex is a first solved cell too (t=2022 post 163): where the\n"
    "   interface turns a corner, such a cell holds the CFDWARP boundary node that\n"
    "   sits diagonally off the corner of the CFDWARP region, a node CFDWARP's 3x3\n"
    "   stencil uses and that no face-sharing cell is centred on.  On a plane\n"
    "   interface every cell sharing a vertex with the layer also shares a face with\n"
    "   it, so nothing changes there.  In parallel the link cells are looped with\n"
    "   begin_c_loop_int_ext, so that the copies of another partition's link cells\n"
    "   mark the vertices they share with this partition's cells. */\n"
    "static Node **warp_lnode = NULL;\n"
    "static int    warp_nlnode = 0, warp_lnodecap = 0;\n"
    "static int warp_ptrcmp(const void *a, const void *b)\n"
    "{\n"
    "  uintptr_t x = (uintptr_t)(*(Node * const *)a), y = (uintptr_t)(*(Node * const *)b);\n"
    "  return (x > y) - (x < y);\n"
    "}\n"
    "static void warp_mark_link_nodes(Domain *d)\n"
    "{\n"
    "  Thread *t;\n"
    "  cell_t c;\n"
    "  int n, i, m;\n"
    "  warp_nlnode = 0;\n"
    "  thread_loop_c(t, d) {\n"
    "    if (THREAD_ID(t) != WARP_LINK_ZONE) continue;\n"
    "#if PARALLEL\n"
    "    begin_c_loop_int_ext(c, t) {\n"
    "#else\n"
    "    begin_c_loop(c, t) {\n"
    "#endif\n"
    "      c_node_loop(c, t, n) {\n"
    "        if (warp_nlnode == warp_lnodecap) {\n"
    "          warp_lnodecap = warp_lnodecap > 0 ? 2*warp_lnodecap : 1024;\n"
    "          warp_lnode = (Node **)realloc(warp_lnode, warp_lnodecap*sizeof(Node *));\n"
    "        }\n"
    "        warp_lnode[warp_nlnode++] = C_NODE(c, t, n);\n"
    "      }\n"
    "#if PARALLEL\n"
    "    } end_c_loop_int_ext(c, t)\n"
    "#else\n"
    "    } end_c_loop(c, t)\n"
    "#endif\n"
    "  }\n"
    "  if (warp_nlnode > 1) {\n"
    "    qsort(warp_lnode, warp_nlnode, sizeof(Node *), warp_ptrcmp);\n"
    "    for (i = 1, m = 1; i < warp_nlnode; i++)\n"
    "      if (warp_lnode[i] != warp_lnode[m-1]) warp_lnode[m++] = warp_lnode[i];\n"
    "    warp_nlnode = m;\n"
    "  }\n"
    "}\n"
    "\n"
    "/* 1 if cell c of thread t shares a face or a vertex with a cell of the link\n"
    "   zone.  A boundary face has no cell on its other side and is skipped. */\n"
    "static int warp_touches_link(cell_t c, Thread *t)\n"
    "{\n"
    "  int n;\n"
    "  face_t f;\n"
    "  Thread *tf, *to;\n"
    "  Node *v;\n"
    "  c_face_loop(c, t, n) {\n"
    "    f  = C_FACE(c, t, n);\n"
    "    tf = C_FACE_THREAD(c, t, n);\n"
    "    if (BOUNDARY_FACE_THREAD_P(tf) || THREAD_T1(tf) == NULL) continue;\n"
    "    if (F_C0(f, tf) == c && THREAD_T0(tf) == t) to = THREAD_T1(tf);\n"
    "    else to = THREAD_T0(tf);\n"
    "    if (to != NULL && THREAD_ID(to) == WARP_LINK_ZONE) return 1;\n"
    "  }\n"
    "  if (warp_nlnode > 0) {\n"
    "    c_node_loop(c, t, n) {\n"
    "      v = C_NODE(c, t, n);\n"
    "      if (bsearch(&v, warp_lnode, warp_nlnode, sizeof(Node *), warp_ptrcmp) != NULL) return 1;\n"
    "    }\n"
    "  }\n"
    "  return 0;\n"
    "}\n"
    "\n");

  if (XNEXTRA > 0) {
    long j;
    fprintf(udf,
      "/* ---- variables beyond velocity, P, T and the species (t=2022 post 161) ----\n"
      "   Each is taken from FLUENT when FLUENT solves it in the cell's zone: k from\n"
      "   C_K, psi from %s, the others from the user-defined scalar given below.\n"
      "   Otherwise, decided cell by cell at run time, so the same UDF serves a\n"
      "   laminar FLUENT case or one without the scalars:\n"
      "     Tv, Te   FLUENT's T: its gas is then in thermal equilibrium\n"
      "     others   CFDWARP's own value in the link cell next door, i.e. zero\n"
      "              gradient across the link; this calls warp_link_target() in\n"
      "              UDF.c, so the two files must be compiled into one library.\n"
      "   Which source each one came from is printed once per FLUENT process. */\n",
      PSIEPS ? "C_D (epsilon)" : "C_O (omega)");
    fprintf(udf, "#define WARP_NXF2W %ld\n", XNEXTRA);
    fprintf(udf,
      "static int warp_xsaid[WARP_NXF2W];\n"
      "static void warp_xsay(int j, int how, const char *name, const char *what)\n"
      "{\n"
      "  if (warp_xsaid[j] & how) return;\n"
      "  warp_xsaid[j] = warp_xsaid[j] | how;\n"
      "  WARP_PRINT(\"\\nwarp: %%s sent to CFDWARP %%s\\n\", name, what);\n"
      "}\n"
      "\n"
      "/* the link cell across the face c shares with the link zone */\n"
      "static int warp_link_nb(cell_t c, Thread *t, cell_t *cl, Thread **tl)\n"
      "{\n"
      "  int n;\n"
      "  face_t f;\n"
      "  Thread *tf;\n"
      "  c_face_loop(c, t, n) {\n"
      "    f  = C_FACE(c, t, n);\n"
      "    tf = C_FACE_THREAD(c, t, n);\n"
      "    if (BOUNDARY_FACE_THREAD_P(tf) || THREAD_T1(tf) == NULL) continue;\n"
      "    if (F_C0(f, tf) == c && THREAD_T0(tf) == t) { *cl = F_C1(f, tf); *tl = THREAD_T1(tf); }\n"
      "    else { *cl = F_C0(f, tf); *tl = THREAD_T0(tf); }\n"
      "    if (*tl != NULL && THREAD_ID(*tl) == WARP_LINK_ZONE) return 1;\n"
      "  }\n"
      "  return 0;\n"
      "}\n"
      "\n"
      "extern double warp_link_target(int v, cell_t c, Thread *t);   /* in UDF.c */\n"
      "\n"
      "/* CFDWARP's own value of variable v (column v of UDF.c's list) next to c */\n"
      "static double warp_own(int v, cell_t c, Thread *t)\n"
      "{\n"
      "  cell_t cl;\n"
      "  Thread *tl;\n"
      "  if (!warp_link_nb(c, t, &cl, &tl)) return 1.0e301;\n"
      "  return warp_link_target(v, cl, tl);\n"
      "}\n"
      "\n");
    (void)j;
  }

  if (RN_N > 0) write_exact_read_head(udf, varnames, numvars, numdim, numspec);
  fprintf(udf,
    "/* Returns 1 if the record is usable, 0 if it must not be sent.  On 0 it has\n"
    "   put the reason in warp_why. */\n"
    "static int warp_fill_record(double *r, cell_t c, Thread *t)\n"
    "{\n"
    "  real xc[ND_ND];\n"
    "  double wsum;\n"
    "  int k;\n"
    "  C_CENTROID(xc, c, t);\n"
    "\n");
  /* the mass fraction left to the one species of a FLUENT case with no species
     model, once the fixed ones are taken off */
  wfixed = 0.0;
  for (e = 0; e < FLS_N; e++) if (FLS_FIXED[e]) wfixed += FLS_VAL[e];
  for (cnt = 0; cnt < numvars; cnt++) {
    if (strcmp(varnames[cnt], "V[0]") == 0)
      fprintf(udf, "  r[%2ld] = C_U(c, t);                  /* %s */\n", cnt, varnames[cnt]);
    else if (strcmp(varnames[cnt], "V[1]") == 0)
      fprintf(udf, "  r[%2ld] = C_V(c, t);                  /* %s */\n", cnt, varnames[cnt]);
    else if (strcmp(varnames[cnt], "V[2]") == 0)
      fprintf(udf, "  r[%2ld] = C_W(c, t);                  /* %s */\n", cnt, varnames[cnt]);
    else if (strcmp(varnames[cnt], "P") == 0)
      fprintf(udf, "  r[%2ld] = C_P(c, t) + warp_Pop;       /* P: C_P is gauge pressure, CFDWARP wants absolute */\n", cnt);
    else if (strcmp(varnames[cnt], "T") == 0)
      fprintf(udf, "  r[%2ld] = C_T(c, t);                  /* T */\n", cnt);
    else if (strncmp(varnames[cnt], "w_", 2) == 0 && numspec == 1)
      fprintf(udf, "  r[%2ld] = 1.0;                        /* %s: single species, FLUENT solves no species equation */\n", cnt, varnames[cnt]);
    else if (strncmp(varnames[cnt], "w_", 2) == 0) {
      e = fluent_species_entry(varnames[cnt]);
      fidx = fluent_species_index(varnames[cnt], flname, (long)sizeof(flname));
      if (e >= 0 && FLS_FIXED[e])
        fprintf(udf, "  r[%2ld] = %.17E;  /* %s: not carried by FLUENT, fixed by -fluentspecies */\n",
                cnt, FLS_VAL[e], varnames[cnt]);
      else if (FLSPEC_NFL == 1)
        fprintf(udf, "  r[%2ld] = %.17E;  /* %s <- FLUENT \"%s\", its only species: 1 minus the fixed ones */\n",
                cnt, 1.0 - wfixed, varnames[cnt], flname);
      else
        fprintf(udf, "  r[%2ld] = C_YI(c, t, %ld);            /* %-4s <- FLUENT \"%s\" */\n",
                cnt, fidx, varnames[cnt], flname);
    }
    else {
      /* k, psi, Tv, Te, ...: classified by classify_extra_vars() */
      char slot[64];
      snprintf(slot, sizeof(slot), "r[%2ld]", cnt);
      write_extra_fill(udf, cnt, varnames[cnt], slot);
    }
  }
  fprintf(udf,
    "\n"
    "  /* x of the file point: the cell's own centroid */\n");
  for (cnt = 0; cnt < numdim; cnt++)
    fprintf(udf, "  r[WARP_NUMVARS + %ld] = (double)xc[%ld];\n", cnt, cnt);
  for (cnt = 0; cnt < numdim; cnt++)
    fprintf(udf, "  r[WARP_NUMVARS + %ld*WARP_ND + %ld] = WARP_DX1_%ld;\n", (long)1, cnt, cnt);
  for (cnt = 0; cnt < numdim; cnt++)
    fprintf(udf, "  r[WARP_NUMVARS + %ld*WARP_ND + %ld] = WARP_DX2_%ld;\n", (long)2, cnt, cnt);
  if (numdim > 2) {
    for (cnt = 0; cnt < numdim; cnt++)
      fprintf(udf, "  r[WARP_NUMVARS + 3*WARP_ND + %ld] = WARP_DX3_%ld;\n", cnt, cnt);
  }
  if (numemf > 0) {
    fprintf(udf,
      "\n"
      "  /* the EMField variables, after the geometry */\n");
    for (cnt = 0; cnt < numemf; cnt++) {
      char slot[64];
      snprintf(slot, sizeof(slot), "r[WARP_IEMF + %ld]", cnt);
      write_extra_fill(udf, numvars + cnt, emfnames[cnt], slot);
    }
  }
  if (RN_N > 0)
    fprintf(udf,
      "\n"
      "  /* -ri: move the record to the read node, adding the cell's gradient */\n"
      "  if (warp_xr != NULL) warp_reconstruct(r, c, t, warp_xr);\n");
  fprintf(udf,
    "\n"
    "  /* ---- refuse anything CFDWARP cannot turn into a thermodynamic state ---- */\n"
    "  for (k = 0; k < WARP_NUMVARS; k++) {\n"
    "    if (!warp_finite(r[k])) {\n"
    "      sprintf(warp_why,\n"
    "              \"variable %%d of the record is not a finite number (%%E) at y=%%E\",\n"
    "              k, r[k], (double)xc[1]);\n"
    "      return 0;\n"
    "    }\n"
    "  }\n");
  if (numemf > 0)
    fprintf(udf,
      "  for (k = 0; k < WARP_NEMF; k++) {\n"
      "    if (!warp_finite(r[WARP_IEMF + k])) {\n"
      "      sprintf(warp_why,\n"
      "              \"EMField variable %%d of the record is not a finite number (%%E) at y=%%E\",\n"
      "              k, r[WARP_IEMF + k], (double)xc[1]);\n"
      "      return 0;\n"
      "    }\n"
      "  }\n");
  fprintf(udf,
    "#if WARP_IT >= 0\n"
    "  if (r[WARP_IT] < WARP_TMIN) {\n"
    "    sprintf(warp_why, \"T = %%E K at y=%%E, which is not a temperature\",\n"
    "            r[WARP_IT], (double)xc[1]);\n"
    "    return 0;\n"
    "  }\n"
    "#endif\n"
    "#if WARP_IP >= 0\n"
    "  if (r[WARP_IP] < WARP_PMIN) {\n"
    "    sprintf(warp_why,\n"
    "            \"absolute P = %%E Pa at y=%%E (C_P gauge %%E + operating %%E). \"\n"
    "            \"CFDWARP wants absolute pressure; check the FLUENT operating pressure\",\n"
    "            r[WARP_IP], (double)xc[1], r[WARP_IP] - warp_Pop, warp_Pop);\n"
    "    return 0;\n"
    "  }\n"
    "#endif\n"
    "#if WARP_NW > 0\n"
    "  wsum = 0.0;\n"
    "  for (k = 0; k < WARP_NW; k++) wsum = wsum + r[WARP_IW + k];\n"
    "  if (wsum < WARP_WSUMMIN) {\n"
    "    sprintf(warp_why,\n"
    "            \"the %%d species mass fractions sum to %%E at y=%%E. Either this \"\n"
    "            \"FLUENT case carries no species, or -fluentspecies does not match \"\n"
    "            \"the FLUENT mixture\",\n"
    "            (int)WARP_NW, wsum, (double)xc[1]);\n"
    "    return 0;\n"
    "  }\n"
    "  if (fabs(wsum - 1.0) > WARP_WSUMTOL) {\n"
    "    warp_nwarn = warp_nwarn + 1;\n"
    "    if (warp_nwarn == 1)\n"
    "      WARP_PRINT(\"\\nwarp: WARNING species fractions sum to %%E, not 1, at y=%%E;\"\n"
    "                 \" renormalising. FLUENT has fewer species than CFDWARP, or\"\n"
    "                 \" -fluentspecies is wrong.\\n\", wsum, (double)xc[1]);\n"
    "  }\n"
    "  for (k = 0; k < WARP_NW; k++) {\n"
    "    if (r[WARP_IW + k] < WARP_WFLOOR) {\n"
    "      wsum = wsum - r[WARP_IW + k] + WARP_WFLOOR;\n"
    "      r[WARP_IW + k] = WARP_WFLOOR;\n"
    "      warp_nfloor = warp_nfloor + 1;\n"
    "    }\n"
    "  }\n"
    "  for (k = 0; k < WARP_NW; k++) r[WARP_IW + k] = r[WARP_IW + k]/wsum;\n"
    "#else\n"
    "  wsum = 1.0;   /* no species in vars_fluid; silences an unused warning */\n"
    "  if (wsum < 0.0) return 0;\n"
    "#endif\n"
    "  return 1;\n"
    "}\n\n");

  fprintf(udf,
    "#if WARP_COUPLED\n"
    "/* Does a file exist?  fopen rather than stat or access, because those two\n"
    "   are not reliably available to the interpreter.  Plain static functions\n"
    "   rather than DEFINE_ hooks, which is why an #if around them is safe -- see\n"
    "   the note further down. */\n"
    "static int warp_exists(const char *path)\n"
    "{\n"
    "  FILE *fp;\n"
    "  fp = fopen(path, \"rb\");\n"
    "  if (fp == NULL) return 0;\n"
    "  fclose(fp);\n"
    "  return 1;\n"
    "}\n"
    "\n"
    "/* Publish a zero-byte stamp.  With WARP_USE_RENAME 1 it goes through a\n"
    "   temporary name; with 0 it is created directly, which is equally safe for a\n"
    "   file that is empty by definition -- it is whole the instant it exists. */\n"
    "static void warp_stamp(const char *path)\n"
    "{\n"
    "  FILE *fp;\n"
    "  char tmpname[512];\n"
    "#if WARP_USE_RENAME\n"
    "  sprintf(tmpname, \"%%s.stamptmp\", path);\n"
    "#else\n"
    "  strcpy(tmpname, path);\n"
    "#endif\n"
    "  fp = fopen(tmpname, \"wb\");\n"
    "  if (!fp) { WARP_PRINT(\"\\nwarp: cannot open %%s\\n\", tmpname); return; }\n"
    "  fclose(fp);\n"
    "#if WARP_USE_RENAME\n"
    "  if (rename(tmpname, path) != 0)\n"
    "    WARP_PRINT(\"\\nwarp: could not rename %%s to %%s\\n\", tmpname, path);\n"
    "#endif\n"
    "}\n"
    "#endif   /* WARP_COUPLED */\n"
    "\n"
    "static void warp_write_file(const char *finalname)\n"
    "{\n"
    "  FILE *fp;\n"
    "  char tmpname[512];\n"
    "  int k;\n"
    "#if WARP_USE_RENAME\n"
    "  sprintf(tmpname, \"%%s.tmp\", finalname);\n"
    "#else\n"
    "  strcpy(tmpname, finalname);\n"
    "#endif\n"
    "  fp = fopen(tmpname, \"wb\");\n"
    "  if (!fp) { WARP_PRINT(\"\\nwarp: cannot open %%s\\n\", tmpname); return; }\n"
    "  /* iter, CFL, effiter, windowis and windowie are the CFDWARP run's own state.\n"
    "     They are written here only so the header is well formed; CFDWARP must not\n"
    "     adopt them on a zone read. */\n");
  if (numemf == 0)
    fprintf(udf,
    "  fprintf(fp, \"WARPINTFORMAT001 numnodes=%%d nf=%%d nd=%%d ns=%%d\"\n"
    "              \" windowis=%%d windowie=%%d iter=%%d effiter_U=%%E effiter_R=%%E\"\n"
    "              \" CFL=%%E time=%%E dt=%%E vars_fluid=\\\"%s\\\" vars_emfield=\\\"NONE\\\"\\n\",\n"
    "          warp_nrec, %ld, WARP_ND, WARP_NS, %ld, %ld, %ld, %.8E, %.8E, %.8E,\n"
    "          (double)CURRENT_TIME, (double)CURRENT_TIMESTEP);\n"
    "  for (k = 0; k < warp_nrec; k++)\n"
    "    fwrite(&warp_buf[k*WARP_RECLEN], sizeof(double), WARP_RECLEN, fp);\n",
    vars_fluid_str, nf, windowis, windowie, iter, effiter_U, effiter_R, CFL);
  else {
    long l;
    fprintf(udf,
    "  /* The EMField section goes out only if FLUENT carries at least one of its\n"
    "     variables; with none, vars_emfield=\"NONE\" and CFDWARP's zone read leaves\n"
    "     its EMField alone, which is what a FLUENT run without them should do. */\n"
    "  {\n"
    "    int emf_on = 0;\n");
    for (l = 0; l < numemf; l++)
      if (XUDS[numvars + l] >= 0)
        fprintf(udf, "    if (N_UDS > %ld) emf_on = 1;   /* %s */\n", XUDS[numvars + l], emfnames[l]);
    fprintf(udf,
    "    fprintf(fp, \"WARPINTFORMAT001 numnodes=%%d nf=%%d nd=%%d ns=%%d\"\n"
    "                \" windowis=%%d windowie=%%d iter=%%d effiter_U=%%E effiter_R=%%E\"\n"
    "                \" CFL=%%E time=%%E dt=%%E vars_fluid=\\\"%s\\\" vars_emfield=\\\"%%s\\\"\\n\",\n"
    "            warp_nrec, %ld, WARP_ND, WARP_NS, %ld, %ld, %ld, %.8E, %.8E, %.8E,\n"
    "            (double)CURRENT_TIME, (double)CURRENT_TIMESTEP, emf_on ? \"%s\" : \"NONE\");\n"
    "    for (k = 0; k < warp_nrec; k++)\n"
    "      fwrite(&warp_buf[k*WARP_RECLEN], sizeof(double), WARP_IEMF, fp);\n"
    "    if (emf_on) {\n"
    "      fprintf(fp, \"WARPINTFORMAT001 numnodes_emfield=%%d nfe=%%d nd=%%d Lc=%%E\"\n"
    "                  \" effiter_U_emfield=%%E effiter_R_emfield=%%E\\n\",\n"
    "              warp_nrec, (int)WARP_NFE, WARP_ND, WARP_LC, WARP_EFFU_EMF, WARP_EFFR_EMF);\n"
    "      for (k = 0; k < warp_nrec; k++) {\n"
    "        fwrite(&warp_buf[k*WARP_RECLEN + WARP_IEMF], sizeof(double), WARP_NEMF, fp);\n"
    "        fwrite(&warp_buf[k*WARP_RECLEN + WARP_NUMVARS], sizeof(double), (WARP_ND+1)*WARP_ND, fp);\n"
    "      }\n"
    "    }\n"
    "    if (!warp_stamped)\n"
    "      WARP_PRINT(\"\\nwarp: EMField variables (%s) %%s\\n\", emf_on ?\n"
    "                 \"sent from FLUENT's user-defined scalars\" :\n"
    "                 \"not sent: FLUENT carries none of them, so CFDWARP keeps its own\");\n"
    "  }\n",
    vars_fluid_str, nf, windowis, windowie, iter, effiter_U, effiter_R, CFL, vars_emfield_str,
    vars_emfield_str);
  }
  fprintf(udf,
    "  fclose(fp);\n"
    "#if WARP_USE_RENAME\n"
    "  /* rename() is atomic on the same filesystem, so CFDWARP never sees a file\n"
    "     that is half written -- a plain fopen(finalname) would race. */\n"
    "  if (rename(tmpname, finalname) != 0) {\n"
    "    WARP_PRINT(\"\\nwarp: could not rename %%s to %%s\\n\", tmpname, finalname);\n"
    "    return;\n"
    "  }\n"
    "#endif\n"
    "  WARP_PRINT(\"\\nwarp: wrote %%d cells to %%s\\n\", warp_nrec, finalname);\n"
    "  /* Once per FLUENT session, name the UDF that is running. A regenerated\n"
    "     file that FLUENT never compiled is otherwise indistinguishable here. */\n"
    "  if (!warp_stamped) {\n"
    "    warp_stamped = 1;\n"
    "    WARP_PRINT(\"warp: this UDF was generated %%s in %%s\\n\",\n"
    "               WARP_F2W_GEN_TIME, WARP_F2W_GEN_DIR);\n"
    "    WARP_PRINT(\"warp:   if that is not the folder FLUENT is running in, FLUENT compiled\\n\");\n"
    "    WARP_PRINT(\"warp:   an old UDF_fluent2warp.c, not the one you just generated.\\n\");\n"
    "  }\n"
    "}\n"
    "\n");

  fprintf(udf,
    "/* The decision, kept in one place because the serial and the parallel sweep\n"
    "   both reach it.  A sweep is publishable only if it refused nothing, lost\n"
    "   nothing to WARP_MAXFACES and collected something: an empty file is a valid\n"
    "   CFDWARP interpolation file with numnodes=0, and the reader accepts it and\n"
    "   changes not one node. */\n"
    "static int warp_publish(const char *finalname)\n"
    "{\n"
    "  if (warp_nbad > 0) {\n"
    "    WARP_PRINT(\"\\nwarp: REFUSING to send exchange data: %%d of %%d cells are \"\n"
    "               \"unusable.\\n      first one: %%s\\n\",\n"
    "               warp_nbad, warp_nbad + warp_nrec, warp_why);\n"
    "    return 0;\n"
    "  }\n"
    "  if (warp_nover > 0) {\n"
    "    sprintf(warp_why, \"%%d first solved cells did not fit in WARP_MAXFACES = %%d; \"\n"
    "            \"the -m file does not list the link cells of this mesh\",\n"
    "            warp_nover, (int)WARP_MAXFACES);\n"
    "    WARP_PRINT(\"\\nwarp: REFUSING to send exchange data: %%s\\n\", warp_why);\n"
    "    return 0;\n"
    "  }\n"
    "  if (warp_nrec == 0) {\n"
    "    sprintf(warp_why, \"no fluid cell shares a face with cell zone %%d. Is \"\n"
    "            \"WARP_LINK_ZONE the ID of the link layer?\", (int)WARP_LINK_ZONE);\n"
    "    WARP_PRINT(\"\\nwarp: REFUSING to send exchange data: %%s\\n\", warp_why);\n"
    "    return 0;\n"
    "  }\n"
    "  if (warp_nfloor > 0)\n"
    "    WARP_PRINT(\"\\nwarp: %%d species fractions below %%.1E raised to it, over %%d cells.\\n\",\n"
    "               warp_nfloor, (double)WARP_WFLOOR, warp_nrec);\n"
    "  warp_write_file(finalname);\n"
    "  return 1;\n"
    "}\n"
    "\n");

  fprintf(udf,
    "/* Give every cell the support its own neighbourhood needs.\n"
    "\n"
    "   h is the distance to the SECOND nearest cell of the layer, not the nearest:\n"
    "   on a stretched layer that is the wider of the two neighbouring gaps, the one\n"
    "   a CFDWARP node sitting in the middle of it has to be reached across.  The\n"
    "   nearest cell centre to any point of the layer then lies within h/2, so\n"
    "   every CFDWARP node gets s <= 0.5 whatever the stretching.  dx1, dx2 [and\n"
    "   dx3] all get h.\n"
    "\n"
    "   Since t=2022 post 163 the layer need not be a plane.  h is measured in all\n"
    "   directions (it used to leave x out, which assumed a layer at one x), and\n"
    "   the directions of dx1, dx2 [, dx3] are those of the CFDWARP grid lines at\n"
    "   the node of the -ii file nearest to the cell (warp_seed), not their average\n"
    "   over the whole interface.  On a plane interface on a Cartesian CFDWARP grid\n"
    "   both are what they were.\n"
    "\n"
    "   O(nrec^2 + nrec*WARP_NSEED) once per exchange, nothing against one FLUENT\n"
    "   iteration, and it needs no sort -- which matters, because the records\n"
    "   arrive in cell-loop order and, in parallel, partition by partition. */\n"
    "static void warp_set_local_support(void)\n"
    "{\n"
    "  int i, j, k, kbest, dim, ja, jb, nend;\n"
    "  double d2, d2a, d2b, h, hmin, hmax, dk, dkbest, dfar;\n"
    "  double *ri;\n"
    "  double *rj;\n"
    "  const double *u1, *u2;\n"
    "#if WARP_ND > 2\n"
    "  const double *u3;\n"
    "#endif\n"
    "  if (warp_nrec < 3) return;   /* too few points to measure a spacing from */\n"
    "  hmin = 0.0; hmax = 0.0; dfar = 0.0; nend = 0;\n"
    "  for (i = 0; i < warp_nrec; i++) {\n"
    "    ri = &warp_buf[i*WARP_RECLEN + WARP_NUMVARS];\n"
    "    d2a = WARP_BIG; d2b = WARP_BIG; ja = -1; jb = -1;\n"
    "    for (j = 0; j < warp_nrec; j++) {\n"
    "      if (j == i) continue;\n"
    "      rj = &warp_buf[j*WARP_RECLEN + WARP_NUMVARS];\n"
    "      d2 = 0.0;\n"
    "      for (dim = 0; dim < WARP_ND; dim++) d2 += (ri[dim]-rj[dim])*(ri[dim]-rj[dim]);\n"
    "      if (d2 < d2a) { d2b = d2a; jb = ja; d2a = d2; ja = j; }\n"
    "      else if (d2 < d2b) { d2b = d2; jb = j; }\n"
    "    }\n"
    "    if (!(d2b > 0.0) || d2b >= WARP_BIG) continue;  /* keep the constant pair */\n"
    "    h = sqrt(d2b);\n"
    "    /* The END of a row of cells (next to a wall, say): its two nearest\n"
    "       neighbours lie on the same side, less than 60 degrees apart, and there\n"
    "       is no gap beyond it to bridge.  The second nearest would reach past the\n"
    "       nearest one, and the CFDWARP node on that neighbour would take a third\n"
    "       of its value from this cell: use the nearest distance instead. */\n"
    "    {\n"
    "      double dot = 0.0;\n"
    "      double *ra = &warp_buf[ja*WARP_RECLEN + WARP_NUMVARS];\n"
    "      double *rb = &warp_buf[jb*WARP_RECLEN + WARP_NUMVARS];\n"
    "      for (dim = 0; dim < WARP_ND; dim++) dot += (ra[dim]-ri[dim])*(rb[dim]-ri[dim]);\n"
    "      if (dot > 0.5*sqrt(d2a*d2b) && d2a > 0.0) { h = sqrt(d2a); nend++; }\n"
    "    }\n"
    "    u1 = warp_dx1u; u2 = warp_dx2u;\n"
    "#if WARP_ND > 2\n"
    "    u3 = warp_dx3u;\n"
    "#endif\n"
    "    if (WARP_NSEED > 0) {\n"
    "      kbest = 0; dkbest = WARP_BIG;\n"
    "      for (k = 0; k < WARP_NSEED; k++) {\n"
    "        dk = 0.0;\n"
    "        for (dim = 0; dim < WARP_ND; dim++)\n"
    "          dk += (ri[dim]-warp_seed[k*WARP_SEEDLEN+dim])*(ri[dim]-warp_seed[k*WARP_SEEDLEN+dim]);\n"
    "        if (dk < dkbest) { dkbest = dk; kbest = k; }\n"
    "      }\n"
    "      u1 = &warp_seed[kbest*WARP_SEEDLEN + 1*WARP_ND];\n"
    "      u2 = &warp_seed[kbest*WARP_SEEDLEN + 2*WARP_ND];\n"
    "#if WARP_ND > 2\n"
    "      u3 = &warp_seed[kbest*WARP_SEEDLEN + 3*WARP_ND];\n"
    "#endif\n"
    "      if (sqrt(dkbest)/h > dfar) dfar = sqrt(dkbest)/h;\n"
    "    }\n"
    "    for (dim = 0; dim < WARP_ND; dim++) {\n"
    "      warp_buf[i*WARP_RECLEN + WARP_NUMVARS + 1*WARP_ND + dim] = u1[dim]*h;\n"
    "      warp_buf[i*WARP_RECLEN + WARP_NUMVARS + 2*WARP_ND + dim] = u2[dim]*h;\n"
    "#if WARP_ND > 2\n"
    "      warp_buf[i*WARP_RECLEN + WARP_NUMVARS + 3*WARP_ND + dim] = u3[dim]*h;\n"
    "#endif\n"
    "    }\n"
    "    if (hmax == 0.0) { hmin = h; hmax = h; }\n"
    "    if (h < hmin) hmin = h;\n"
    "    if (h > hmax) hmax = h;\n"
    "  }\n"
    "  if (!warp_dx_reported && hmax > 0.0) {\n"
    "    warp_dx_reported = 1;\n"
    "    WARP_PRINT(\"warp: %%d first solved cells next to link zone %%d (sharing a face or a\"\n"
    "               \" vertex with it), %%d of them row ends; spacing %%.4E to %%.4E m.\\n\",\n"
    "               warp_nrec, (int)WARP_LINK_ZONE, nend, hmin, hmax);\n"
    "    if (WARP_NSEED > 0)\n"
    "      WARP_PRINT(\"warp: support directions from the nearest of %%d CFDWARP nodes, at most\"\n"
    "                 \" %%.2f local spacings away.\\n\", (int)WARP_NSEED, dfar);\n"
    "    if (dfar > 3.0)\n"
    "      WARP_PRINT(\"warp: WARNING a first solved cell lies %%.1f spacings from every node of\\n\"\n"
    "                 \"      the -ii file: write the seed and w2f.int over a zone that covers\\n\"\n"
    "                 \"      the whole link layer.\\n\", dfar);\n"
    "  }\n"
    "}\n"
    "\n");

  if (RN_N == 0) {
  fprintf(udf,
    "/* Sweep the first solved cells into warp_buf and publish them under\n"
    "   finalname.  Returns 2 if THIS rank wrote the file, 1 if the call succeeded\n"
    "   but this rank had nothing to publish, 0 if the sweep produced nothing\n"
    "   CFDWARP could use -- in which case warp_why says what was wrong and NOTHING\n"
    "   is published.\n"
    "\n"
    "   The 2-versus-1 distinction is what keeps the stamp behind the payload.  In\n"
    "   a parallel FLUENT -- which is any -t, including -t1 -- the HOST also runs\n"
    "   DEFINE_EXECUTE_AT_END, its half of this function is compiled out by the\n"
    "   #if RP_NODE below, so it writes nothing.  Only the rank that returns 2\n"
    "   stamps. */\n"
    "static int warp_collect_and_write(const char *finalname)\n"
    "{\n"
    "  Domain *d;\n"
    "  Thread *t;\n"
    "  cell_t c;\n"
    "\n"
    "  warp_Pop = RP_Get_Real(\"operating-pressure\");\n"
    "  d = Get_Domain(1);\n"
    "  warp_nrec  = 0;\n"
    "  warp_nbad  = 0;\n"
    "  warp_nover = 0;\n"
    "  warp_nwarn = 0;\n"
    "  warp_nfloor = 0;\n"
    "  strcpy(warp_why, \"\");\n"
    "\n"
    "#if !PARALLEL\n"
    "  /* serial: host and node are the same process, no message passing at all */\n"
    "  warp_mark_link_nodes(d);\n");
  fprintf(udf, SWEEP_CELLS, "begin_c_loop", "end_c_loop");
  fprintf(udf,
    "  warp_set_local_support();\n"
    "  return warp_publish(finalname) ? 2 : 0;   /* 2 = this rank published */\n"
    "#else\n"
    "  /* parallel: every node fills its own part, node-0 collects it (only node-0\n"
    "     may talk to the host), and node-0 writes the file. */\n"
    "#if RP_NODE\n"
    "  {\n"
    "    int i, n[4];\n"
    "    warp_mark_link_nodes(d);\n");
  fprintf(udf, SWEEP_CELLS, "begin_c_loop_int", "end_c_loop_int");
  fprintf(udf,
    "    if (I_AM_NODE_ZERO_P) {\n"
    "      compute_node_loop_not_zero(i) {\n"
    "        /* good records, refused ones, records that did not fit, floored\n"
    "           fractions -- in that order.  A node that refused every cell must\n"
    "           not look like a node that simply holds no part of the layer. */\n"
    "        PRF_CRECV_INT(i, n, 4, i);\n"
    "        warp_nbad += n[1];\n"
    "        warp_nover += n[2];\n"
    "        warp_nfloor += n[3];\n"
    "        if (n[0] > 0 && warp_nrec + n[0] <= WARP_MAXFACES) {\n"
    "          PRF_CRECV_REAL(i, &warp_buf[warp_nrec*WARP_RECLEN], n[0]*WARP_RECLEN, i);\n"
    "          warp_nrec += n[0];\n"
    "        } else if (n[0] > 0) {\n"
    "          /* still has to be received, or the next exchange reads it */\n"
    "          static double warp_sink[WARP_MAXFACES * WARP_RECLEN];\n"
    "          PRF_CRECV_REAL(i, warp_sink, n[0]*WARP_RECLEN, i);\n"
    "          warp_nover += n[0];\n"
    "        }\n"
    "      }\n"
    "      warp_set_local_support();\n"
    "      return warp_publish(finalname) ? 2 : 0;   /* 2 = this rank published */\n"
    "    } else {\n"
    "      n[0] = warp_nrec;\n"
    "      n[1] = warp_nbad;\n"
    "      n[2] = warp_nover;\n"
    "      n[3] = warp_nfloor;\n"
    "      PRF_CSEND_INT(node_zero, n, 4, myid);\n"
    "      if (n[0] > 0) PRF_CSEND_REAL(node_zero, warp_buf, n[0]*WARP_RECLEN, myid);\n"
    "    }\n"
    "  }\n"
    "#endif\n"
    "  return 1;   /* the host and every node but node-0: nothing published, and\n"
    "                 deliberately NOT 2, so that warp_exchange does not stamp */\n"
    "#endif\n"
    "}\n"
    "\n");
  } else {
  fputs(
    "/* -ri: for every read node, the fluid cell (not the link zone) that holds it;\n"
    "   failing that, the one whose centroid is nearest.  Each rank looks at its\n"
    "   interior cells; node-0 keeps, node by node, the best cell over all ranks. */\n"
    "#if PARALLEL\n"
    "#define WARP_RLOOP     begin_c_loop_int\n"
    "#define WARP_RLOOP_END end_c_loop_int\n"
    "#else\n"
    "#define WARP_RLOOP     begin_c_loop\n"
    "#define WARP_RLOOP_END end_c_loop\n"
    "#endif\n"
    "static int    warp_rin[WARP_NREAD];    /* 1 inside, 0 nearest centroid, -1 none */\n"
    "static int    warp_rok[WARP_NREAD];    /* the record passed warp_fill_record    */\n"
    "static double warp_rd2[WARP_NREAD];    /* centroid to node, squared             */\n"
    "static int    warp_rsaid = 0;\n"
    "\n"
    "#if !PARALLEL || RP_NODE\n"
    "static int warp_cell_holds(cell_t c, Thread *t, const double *x)\n"
    "{\n"
    "  int n, dim;\n"
    "  face_t f;\n"
    "  Thread *tf;\n"
    "  real A[ND_ND], xf[ND_ND], xc[ND_ND];\n"
    "  double s, an, lc, sgn;\n"
    "  C_CENTROID(xc, c, t);\n"
    "  c_face_loop(c, t, n) {\n"
    "    f  = C_FACE(c, t, n);\n"
    "    tf = C_FACE_THREAD(c, t, n);\n"
    "    F_AREA(A, f, tf);\n"
    "    F_CENTROID(xf, f, tf);\n"
    "    sgn = (F_C0(f, tf) == c && THREAD_T0(tf) == t) ? 1.0 : -1.0;\n"
    "    s = 0.0; an = 0.0; lc = 0.0;\n"
    "    for (dim = 0; dim < WARP_ND; dim++) {\n"
    "      s  += sgn*(double)A[dim]*(x[dim] - (double)xf[dim]);\n"
    "      an += (double)A[dim]*(double)A[dim];\n"
    "      lc += ((double)xf[dim] - (double)xc[dim])*((double)xf[dim] - (double)xc[dim]);\n"
    "    }\n"
    "    if (an > 0.0 && s/sqrt(an) > 1.0e-7*sqrt(lc)) return 0;\n"
    "  }\n"
    "  return 1;\n"
    "}\n"
    "\n"
    "static void warp_sweep_readnodes(Domain *d)\n"
    "{\n"
    "  Thread *t;\n"
    "  cell_t c;\n"
    "  int k, dim, in;\n"
    "  real xc[ND_ND];\n"
    "  double d2;\n"
    "  static cell_t  bc[WARP_NREAD];\n"
    "  static Thread *bt[WARP_NREAD];\n"
    "  for (k = 0; k < WARP_NREAD; k++) { warp_rin[k] = -1; warp_rd2[k] = WARP_BIG; warp_rok[k] = 0; }\n"
    "  thread_loop_c(t, d) {\n"
    "    if (!FLUID_THREAD_P(t) || THREAD_ID(t) == WARP_LINK_ZONE) continue;\n"
    "    WARP_RLOOP(c, t) {\n"
    "      C_CENTROID(xc, c, t);\n"
    "      for (dim = 0; dim < WARP_ND; dim++)\n"
    "        if ((double)xc[dim] < warp_rbox[dim] - WARP_RPAD || (double)xc[dim] > warp_rbox[WARP_ND+dim] + WARP_RPAD) break;\n"
    "      if (dim == WARP_ND) {\n"
    "        for (k = 0; k < WARP_NREAD; k++) {\n"
    "          d2 = 0.0;\n"
    "          for (dim = 0; dim < WARP_ND; dim++)\n"
    "            d2 += ((double)xc[dim] - warp_rnode[k*WARP_ND+dim])*((double)xc[dim] - warp_rnode[k*WARP_ND+dim]);\n"
    "          if (d2 > WARP_RPAD*WARP_RPAD) continue;\n"
    "          in = warp_cell_holds(c, t, &warp_rnode[k*WARP_ND]);\n"
    "          if (in > warp_rin[k] || (in == warp_rin[k] && d2 < warp_rd2[k])) {\n"
    "            warp_rin[k] = in; warp_rd2[k] = d2; bc[k] = c; bt[k] = t;\n"
    "          }\n"
    "        }\n"
    "      }\n"
    "    } WARP_RLOOP_END(c, t)\n"
    "  }\n"
    "  for (k = 0; k < WARP_NREAD; k++) {\n"
    "    if (warp_rin[k] < 0) continue;\n"
    "    warp_xr = &warp_rnode[k*WARP_ND];\n"
    "    warp_rok[k] = warp_fill_record(&warp_buf[k*WARP_RECLEN], bc[k], bt[k]);\n"
    "    warp_xr = NULL;\n"
    "  }\n"
    "}\n"
    "#endif\n"
    "\n"
    "/* -ri: each record sits ON its read node, so its support only has to keep the\n"
    "   neighbours out: dx1, dx2 [, dx3] keep the directions warp_set_local_support\n"
    "   gave them and get length 0.9 times the distance to the nearest other record.\n"
    "   CFDWARP then gives its own record w = 1 and every other one the 3e-4 floor. */\n"
    "static void warp_shrink_support(void)\n"
    "{\n"
    "  int i, j, dim, m;\n"
    "  double d2, d2a, h, len, hmin, hmax;\n"
    "  double *ri, *rj;\n"
    "  hmin = WARP_BIG; hmax = 0.0;\n"
    "  for (i = 0; i < warp_nrec; i++) {\n"
    "    ri = &warp_buf[i*WARP_RECLEN + WARP_NUMVARS];\n"
    "    d2a = WARP_BIG;\n"
    "    for (j = 0; j < warp_nrec; j++) {\n"
    "      if (j == i) continue;\n"
    "      rj = &warp_buf[j*WARP_RECLEN + WARP_NUMVARS];\n"
    "      d2 = 0.0;\n"
    "      for (dim = 0; dim < WARP_ND; dim++) d2 += (ri[dim]-rj[dim])*(ri[dim]-rj[dim]);\n"
    "      if (d2 < d2a) d2a = d2;\n"
    "    }\n"
    "    if (!(d2a > 0.0) || d2a >= WARP_BIG) continue;\n"
    "    h = 0.9*sqrt(d2a);\n"
    "    for (m = 1; m <= WARP_ND; m++) {\n"
    "      len = 0.0;\n"
    "      for (dim = 0; dim < WARP_ND; dim++) len += ri[m*WARP_ND+dim]*ri[m*WARP_ND+dim];\n"
    "      len = sqrt(len);\n"
    "      if (len > 0.0) for (dim = 0; dim < WARP_ND; dim++) ri[m*WARP_ND+dim] *= h/len;\n"
    "    }\n"
    "    if (h < hmin) hmin = h;\n"
    "    if (h > hmax) hmax = h;\n"
    "  }\n"
    "  if (warp_rsaid == 1) {\n"
    "    warp_rsaid = 2;\n"
    "    WARP_PRINT(\"warp: exact read: supports 0.9 x nearest record, %.4E to %.4E m.\\n\", hmin, hmax);\n"
    "  }\n"
    "}\n"
    "\n"
    "/* Sweep the read nodes into warp_buf (record k = read node k) and publish them\n"
    "   under finalname.  Returns 2 if THIS rank wrote the file, 1 if the call\n"
    "   succeeded but this rank had nothing to publish, 0 if nothing usable came\n"
    "   out -- then warp_why says why and NOTHING is published. */\n"
    "static int warp_collect_and_write(const char *finalname)\n"
    "{\n"
    "  Domain *d;\n"
    "  int k, nin, nmiss;\n"
    "  double dfar;\n"
    "#if PARALLEL && RP_NODE\n"
    "  int i, n[2];\n"
    "  static int    rin[WARP_NREAD], rok[WARP_NREAD];\n"
    "  static double rd2[WARP_NREAD];\n"
    "  static double rbuf[WARP_NREAD * WARP_RECLEN];\n"
    "#endif\n"
    "\n"
    "  warp_Pop = RP_Get_Real(\"operating-pressure\");\n"
    "  d = Get_Domain(1);\n"
    "  warp_nrec  = 0;\n"
    "  warp_nbad  = 0;\n"
    "  warp_nover = 0;\n"
    "  warp_nwarn = 0;\n"
    "  warp_nfloor = 0;\n"
    "  warp_nsing = 0;\n"
    "  strcpy(warp_why, \"\");\n"
    "  k = 0; nin = 0; nmiss = 0; dfar = 0.0;\n"
    "#if !PARALLEL || RP_NODE\n"
    "  warp_sweep_readnodes(d);\n"
    "#endif\n"
    "#if PARALLEL && RP_NODE\n"
    "  if (!I_AM_NODE_ZERO_P) {\n"
    "    n[0] = warp_nfloor; n[1] = warp_nsing;\n"
    "    PRF_CSEND_INT(node_zero, n, 2, myid);\n"
    "    PRF_CSEND_INT(node_zero, warp_rin, WARP_NREAD, myid);\n"
    "    PRF_CSEND_INT(node_zero, warp_rok, WARP_NREAD, myid);\n"
    "    PRF_CSEND_REAL(node_zero, warp_rd2, WARP_NREAD, myid);\n"
    "    PRF_CSEND_REAL(node_zero, warp_buf, WARP_NREAD*WARP_RECLEN, myid);\n"
    "    return 1;\n"
    "  }\n"
    "  compute_node_loop_not_zero(i) {\n"
    "    PRF_CRECV_INT(i, n, 2, i);\n"
    "    PRF_CRECV_INT(i, rin, WARP_NREAD, i);\n"
    "    PRF_CRECV_INT(i, rok, WARP_NREAD, i);\n"
    "    PRF_CRECV_REAL(i, rd2, WARP_NREAD, i);\n"
    "    PRF_CRECV_REAL(i, rbuf, WARP_NREAD*WARP_RECLEN, i);\n"
    "    warp_nfloor += n[0];\n"
    "    warp_nsing  += n[1];\n"
    "    for (k = 0; k < WARP_NREAD; k++) {\n"
    "      if (rin[k] > warp_rin[k] || (rin[k] == warp_rin[k] && rin[k] >= 0 && rd2[k] < warp_rd2[k])) {\n"
    "        int m;\n"
    "        warp_rin[k] = rin[k]; warp_rok[k] = rok[k]; warp_rd2[k] = rd2[k];\n"
    "        for (m = 0; m < WARP_RECLEN; m++) warp_buf[k*WARP_RECLEN + m] = rbuf[k*WARP_RECLEN + m];\n"
    "      }\n"
    "    }\n"
    "  }\n"
    "#endif\n"
    "#if PARALLEL && !RP_NODE\n"
    "  return 1;   /* the host: nothing published, and NOT 2, so it does not stamp */\n"
    "#else\n"
    "  for (k = 0; k < WARP_NREAD; k++) {\n"
    "    if (warp_rin[k] < 0) { nmiss++; continue; }\n"
    "    if (warp_rin[k] == 1) nin++;\n"
    "    else if (sqrt(warp_rd2[k]) > dfar) dfar = sqrt(warp_rd2[k]);\n"
    "    if (!warp_rok[k]) warp_nbad++;\n"
    "  }\n"
    "  if (nmiss > 0) {\n"
    "    sprintf(warp_why, \"%d of the %d CFDWARP read nodes of -ri have no FLUENT fluid cell within \"\n"
    "            \"%E m: is the -ri file the read line, and does FLUENT's fluid zone cover it?\",\n"
    "            nmiss, (int)WARP_NREAD, (double)WARP_RPAD);\n"
    "    WARP_PRINT(\"\\nwarp: REFUSING to send exchange data: %s\\n\", warp_why);\n"
    "    return 0;\n"
    "  }\n"
    "  warp_nrec = WARP_NREAD;\n"
    "  if (!warp_rsaid) {\n"
    "    warp_rsaid = 1;\n"
    "    WARP_PRINT(\"\\nwarp: exact read: %d CFDWARP read nodes, %d inside a FLUENT fluid cell, %d given the\"\n"
    "               \" nearest cell (centroid at most %.3E m away); %d gradient fits fell back to the cell value.\\n\",\n"
    "               (int)WARP_NREAD, nin, (int)WARP_NREAD - nin, dfar, warp_nsing);\n"
    "  }\n"
    "  warp_set_local_support();\n"
    "  warp_shrink_support();\n"
    "  return warp_publish(finalname) ? 2 : 0;   /* 2 = this rank published */\n"
    "#endif\n"
    "}\n"
    "\n"
    "\n", udf);
  }

  fprintf(udf,
    "/* ---------------- rendezvous with the CFDWARP run ------------------------\n"
    "   Every message is a NEW file carrying the exchange number, published by\n"
    "   rename() once it is whole, and nothing is ever deleted.  A single flag\n"
    "   that one side creates and the other deletes cannot tell \"the peer has not\n"
    "   answered yet\" apart from \"the peer answered and I consumed it\", so a flag\n"
    "   left over from a previous run makes one side read stale data and a flag\n"
    "   deleted twice deadlocks both.\n"
    "\n"
    "       xchg/w2f.<n>.int    payload, CFDWARP -> FLUENT\n"
    "       xchg/w2f.<n>.ready  stamp, appears only once the payload is whole AND\n"
    "                           warp2fluent has turned it into the profile file\n"
    "       xchg/w2f.<n>.installed  WARP_TRANSIENT only: written by UDF.c's\n"
    "                           warp_wait_and_load once it has actually loaded\n"
    "                           that profile. .ready says CFDWARP sent it;\n"
    "                           .installed says FLUENT is using it, and only the\n"
    "                           second one licenses an answer\n"
    "       xchg/f2w.<n>.int    payload, FLUENT -> CFDWARP, written here\n"
    "       xchg/f2w.<n>.ready  stamp, written here\n"
    "       xchg/STOP           either side may create it; both then leave\n"
    "       xchg/ERROR          this side found data it will not send; the text in\n"
    "                           it says what, and warp2fluent -exchange fails on it\n"
    "                           at once instead of waiting out its timeout\n"
    "\n"
    "   Nothing here refers to a symbol of UDF.c.  Reloading the profiles CFDWARP\n"
    "   sends is UDF.c's own warp_reload_at_end, watching the same stamps, because\n"
    "   an interpreted UDF cannot resolve another interpreted file's symbols.  Both\n"
    "   Execute-At-End functions have to be selected under Function Hooks.\n"
    "\n"
    "   This function does NOT block.  It looks once per iteration and returns, so\n"
    "   FLUENT keeps iterating on the profile it already has while CFDWARP works.\n"
    "   A blocking wait inside DEFINE_EXECUTE_AT_END would freeze the FLUENT GUI,\n"
    "   burn a core, and needs a portable sleep the interpreter does not have.\n"
    "   The extra iterations are not wasted: they are ordinary FLUENT iterations\n"
    "   on the last profile CFDWARP sent.\n"
    "\n"
    "   THAT REASONING IS A STEADY-RUN REASONING and it does not carry over.  In a\n"
    "   transient run the extra passes are not iterations on the last profile,\n"
    "   they are TIME STEPS taken on it, and the physical time FLUENT has reached\n"
    "   is then no longer the time CFDWARP thinks it is at.  So WARP_TRANSIENT 1\n"
    "   moves the waiting into warp_wait_and_load in UDF.c, an Adjust hook, which\n"
    "   blocks at the START of the time step, where the profile can still change\n"
    "   the step about to be solved.  This function stays non-blocking either way;\n"
    "   in the transient case there is simply nothing left for it to wait for.\n"
    "\n"
    "   BOTH Execute-At-End functions below are compiled whatever WARP_COUPLED is\n"
    "   set to, and each one tests it itself.  They have to be: Build generates\n"
    "   libudf/src/udf_names.c by scanning this file, as text and with no\n"
    "   preprocessing, for lines whose first word begins with a DEFINE_ prefix,\n"
    "   and it declares every name it finds and puts it in udf_data[].  One that\n"
    "   sits in the dead half of an #if is then declared and never defined; the\n"
    "   library still links, a shared object being allowed to carry undefined\n"
    "   symbols, and Load then fails with\n"
    "       Error: undefined symbol: warp_exchange\n"
    "       Error: undefined symbol: write_cfdwarp_interpolation_file\n"
    "   leaving nothing in the library available.  Select the one that matches\n"
    "   WARP_COUPLED under Function Hooks; the other one says so and returns.\n"
    "   ---------------------------------------------------------------------- */\n"
    "\n"
    "#if WARP_COUPLED\n"
    "/* Write the refusal where the CFDWARP side can see it, then stop taking part.\n"
    "   Leaving no answer at all would work too -- warp2fluent -exchange times out --\n"
    "   but that costs its whole timeout and says nothing about why.  A plain static\n"
    "   function, not a DEFINE_, so an #if around it is harmless. */\n"
    "static void warp_error(const char *why)\n"
    "{\n"
    "  FILE *fp;\n"
    "  char path[512];\n"
    "  sprintf(path, \"%%s/ERROR\", WARP_XCHG);\n"
    "  fp = fopen(path, \"w\");\n"
    "  if (fp) { fprintf(fp, \"FLUENT side refused to send: %%s\\n\", why); fclose(fp); }\n"
    "  WARP_PRINT(\"warp: wrote %%s; the CFDWARP side will stop on it.\\n\", path);\n"
    "}\n"
    "\n"
    "static int warp_n     = 0;   /* exchange number this side is working on */\n"
    "static int warp_have  = 0;   /* CFDWARP's message n is in and installed */\n"
    "#if !WARP_TRANSIENT\n"
    "static int warp_iter0 = 0;   /* N_ITER when it was installed            */\n"
    "#endif\n"
    "static int warp_done  = 0;   /* STOP seen, this side is finished        */\n"
    "static int warp_resumed = 0; /* warp_n recovered from the directory yet? */\n"
    "\n"
    "/* warp_n is a static of this library, and a library static goes back to 0\n"
    "   every time FLUENT reloads libudf -- which re-reading the case does.  The\n"
    "   CFDWARP side does not have that problem: it keeps its counter in\n"
    "   xchg/seq, on disk, because a SOAP control file cannot hold one.  Left\n"
    "   alone, the two counters therefore drift apart the first time the case is\n"
    "   re-read, and since the rendezvous never deletes a message this side then\n"
    "   answers requests it has already answered while CFDWARP consumes replies\n"
    "   it never asked for.  Recover the number from the directory instead, the\n"
    "   same way the other side recovers it from xchg/seq: the highest answered\n"
    "   exchange plus one.  Only fopen is used, so this stays inside what the\n"
    "   interpreted UDF can do -- no opendir, no scandir. */\n"
    "static void warp_resume(void)\n"
    "{\n"
    "  char path[512];\n"
    "  int k;\n"
    "  warp_resumed = 1;\n"
    "  for (k = 0; k < 1000000; k++) {\n"
    "    sprintf(path, \"%%s/f2w.%%d.ready\", WARP_XCHG, k);\n"
    "    if (!warp_exists(path)) break;\n"
    "    warp_n = k + 1;\n"
    "  }\n"
    "  if (warp_n > 0) {\n"
    "    WARP_PRINT(\"\\nwarp: %%s already holds %%d answered exchanges; resuming at %%d.\\n\",\n"
    "               WARP_XCHG, warp_n, warp_n);\n"
    "    WARP_PRINT(\"warp:   this counter is a libudf static and restarts at 0 whenever the\\n\");\n"
    "    WARP_PRINT(\"warp:   case is re-read, so it is taken from the directory, not from 0.\\n\");\n"
    "    WARP_PRINT(\"warp:   If you meant to start a new coupled run, stop FLUENT, empty %%s\\n\", WARP_XCHG);\n"
    "    WARP_PRINT(\"warp:   and restart both codes -- do not delete %%s/seq on its own.\\n\", WARP_XCHG);\n"
    "  }\n"
    "}\n"
    "#endif\n"
    "\n"
    "DEFINE_EXECUTE_AT_END(warp_exchange)\n"
    "{\n"
    "#if !WARP_COUPLED\n"
    "  /* Compiled but inactive, so that this name resolves at Load whatever\n"
    "     WARP_COUPLED is.  Says so once: a hook selected under Function Hooks\n"
    "     that returns in silence is how a coupling looks alive and is not. */\n"
    "  static int warp_said = 0;\n"
    "  if (!warp_said) {\n"
    "    warp_said = 1;\n"
    "    WARP_PRINT(\"warp: warp_exchange is inactive, WARP_COUPLED is 0.\\n\");\n"
    "    WARP_PRINT(\"      Select write_cfdwarp_interpolation_file instead, or\\n\");\n"
    "    WARP_PRINT(\"      set WARP_COUPLED 1 here and in UDF.c for a coupled run.\\n\");\n"
    "  }\n"
    "#else\n"
    "  char path[512];\n"
    "  int warp_rc;\n"
    "\n"
    "  if (warp_done) return;\n"
    "  if (!warp_resumed) warp_resume();\n"
    "\n"
    "  sprintf(path, \"%%s/STOP\", WARP_XCHG);\n"
    "  if (warp_exists(path)) {\n"
    "    warp_done = 1;\n"
    "    WARP_PRINT(\"\\nwarp: STOP seen after %%d exchanges, CFDWARP has finished.\\n\", warp_n);\n"
    "    WARP_PRINT(\"warp: this zone keeps the last profile CFDWARP sent; stop FLUENT from\\n\");\n"
    "    WARP_PRINT(\"      the journal or the GUI once its own residuals are down.\\n\");\n"
    "    return;\n"
    "  }\n"
    "\n"
    "#if WARP_TRANSIENT\n"
    "  /* ---- transient ---------------------------------------------------------\n"
    "     One exchange per WARP_INTERVAL time steps, I for short.  The profile for\n"
    "     this window was installed at the START of time step m with (m-1)%%I == 0,\n"
    "     by warp_wait_and_load in UDF.c, which blocked until it was there.  So the\n"
    "     answer is due here at the END of the last step of the window, m%%I == 0,\n"
    "     and there is nothing to wait for: the state being sent is FLUENT's state\n"
    "     at physical time CURRENT_TIME, computed from CFDWARP's own message.\n"
    "     Both halves derive the window from N_TIME and WARP_INTERVAL alone, so\n"
    "     they share no symbol and cannot disagree about whose turn it is. */\n"
    "  if ((int)N_TIME < 1) return;              /* the call before the march */\n"
    "  if ((int)N_TIME %% WARP_INTERVAL != 0) return;\n"
    "\n"
    "  sprintf(path, \"%%s/w2f.%%d.installed\", WARP_XCHG, warp_n);\n"
    "  if (!warp_exists(path)) {\n"
    "    /* The profile for this window was never INSTALLED -- which is not the\n"
    "       same as CFDWARP not having sent it.  warp_wait_and_load in UDF.c\n"
    "       creates this file after it has loaded the profile, so its absence at\n"
    "       the end of the window means that hook is not selected under Function\n"
    "       Hooks -> Adjust, and the window was solved on whatever FLUENT was\n"
    "       already holding.  Answering from it would hand CFDWARP a state that\n"
    "       is not a response to its own message, which is invisible from the\n"
    "       CFDWARP end and produces a plausible converged-looking wrong answer.\n"
    "       So: say so, once, and let CFDWARP time out instead. */\n"
    "    if (!warp_have) {\n"
    "      warp_have = 1;   /* reused here only to say this once */\n"
    "      WARP_PRINT(\"\\nwarp: NOT answering exchange %%d at time step %%d: %%s is not\"\n"
    "                 \" there.\\n\", warp_n, (int)N_TIME, path);\n"
    "      WARP_PRINT(\"      This is the transient build (WARP_TRANSIENT 1). That file is\\n\");\n"
    "      WARP_PRINT(\"      written by warp_wait_and_load in UDF.c once it has installed the\\n\");\n"
    "      WARP_PRINT(\"      profile, so it is missing because that hook is not selected under\\n\");\n"
    "      WARP_PRINT(\"      Function Hooks -> Adjust. Select it and restart the run.\\n\");\n"
    "    }\n"
    "    return;\n"
    "  }\n"
    "  warp_have = 0;\n"
    "\n"
    "#else\n"
    "  if (!warp_have) {\n"
    "    /* Waiting for CFDWARP.  warp2fluent -exchange has already converted\n"
    "       w2f.<n>.int, so the interpolated profile file that the DEFINE_PROFILEs\n"
    "       in UDF.c read is on disk by the time this stamp appears; UDF.c's own\n"
    "       warp_reload_at_end picks it up on this same iteration. */\n"
    "    sprintf(path, \"%%s/w2f.%%d.ready\", WARP_XCHG, warp_n);\n"
    "    if (!warp_exists(path)) return;\n"
    "    warp_have  = 1;\n"
    "    warp_iter0 = (int)N_ITER;\n"
    "    WARP_PRINT(\"\\nwarp: exchange %%d in at iteration %%d\\n\", warp_n, (int)N_ITER);\n"
    "    return;\n"
    "  }\n"
    "\n"
    "  /* Have it.  Give FLUENT WARP_INTERVAL iterations to respond to the new\n"
    "     inflow profile, then publish payload and stamp, in that order. */\n"
    "  if ((int)N_ITER - warp_iter0 < WARP_INTERVAL) return;\n"
    "#endif\n"
    "\n"
    "  sprintf(path, \"%%s/f2w.%%d.int\", WARP_XCHG, warp_n);\n"
    "  warp_rc = warp_collect_and_write(path);\n"
    "  if (!warp_rc) {\n"
    "    /* Deliberately publish no stamp: CFDWARP must not receive this. */\n"
    "    warp_error(warp_why);\n"
    "    warp_done = 1;\n"
    "    return;\n"
    "  }\n"
    "  sprintf(path, \"%%s/f2w.%%d.ready\", WARP_XCHG, warp_n);\n"
    "  /* Only the rank that actually wrote the payload may say it is there.  The\n"
    "     host writes nothing -- its half of the sweep is inside #if RP_NODE -- and\n"
    "     stamping from it raced node-0 and killed coupled runs mid-exchange. */\n"
    "  if (warp_rc == 2) warp_stamp(path);\n"
    "#if WARP_TRANSIENT\n"
    "  WARP_PRINT(\"warp: exchange %%d answered at the end of time step %%d, t=%%.6E s,\"\n"
    "             \" dt=%%.6E s\\n\", warp_n, (int)N_TIME, (double)CURRENT_TIME,\n"
    "             (double)CURRENT_TIMESTEP);\n"
    "#else\n"
    "  WARP_PRINT(\"warp: exchange %%d answered at iteration %%d\\n\", warp_n, (int)N_ITER);\n"
    "#endif\n"
    "  warp_have = 0;\n"
    "  warp_n++;\n"
    "#endif\n"
    "}\n"
    "\n"
    "/* The one-shot writer: write WARP_FILENAME every WARP_INTERVAL iterations --\n"
    "   time steps, with WARP_TRANSIENT 1 -- and never wait for anybody.  Active\n"
    "   only when WARP_COUPLED is 0, compiled either way for the reason given\n"
    "   above.  It overwrites WARP_FILENAME each time, so what is left on disk at\n"
    "   the end of a transient run is the LAST time level written, not a history;\n"
    "   if you want the history, WARP_COUPLED 0 is the wrong mode -- run the\n"
    "   rendezvous, where every time level is kept as xchg/f2w.<n>.int. */\n"
    "DEFINE_EXECUTE_AT_END(write_cfdwarp_interpolation_file)\n"
    "{\n"
    "#if WARP_COUPLED\n"
    "  static int warp_said1 = 0;\n"
    "  if (!warp_said1) {\n"
    "    warp_said1 = 1;\n"
    "    WARP_PRINT(\"warp: write_cfdwarp_interpolation_file is inactive, WARP_COUPLED is 1.\\n\");\n"
    "    WARP_PRINT(\"      Select warp_exchange instead; it writes the same file, in turn\\n\");\n"
    "    WARP_PRINT(\"      with CFDWARP, as %%s/f2w.<n>.int.\\n\", WARP_XCHG);\n"
    "  }\n"
    "#else\n"
    "#if WARP_TRANSIENT\n"
    "  if (N_TIME == 0 || N_TIME %% WARP_INTERVAL != 0) return;\n"
    "#else\n"
    "  if (N_ITER == 0 || N_ITER %% WARP_INTERVAL != 0) return;\n"
    "#endif\n"
    "  (void)warp_collect_and_write(WARP_FILENAME);\n"
    "#endif\n"
    "}\n");
  fclose(udf);
}


/* -ri: the positions of the records of a CFDWARP interpolation file (fluid section) */
static double *read_int_positions(const char *fn, long nd_expect, long *n_out) {
  FILE *fp;
  char *hdr, *at, *q;
  long nn=0, nd=0, nv=0, rec, l, dim;
  double *buf, *x;
  int inword=0;
  fp=fopen(fn,"rb");
  if (fp==NULL) { fprintf(stderr,"\n-ri: cannot open %s\n\n",fn); exit(EXIT_FAILURE); }
  hdr=(char *)malloc(65536);
  if (fgets(hdr,65536,fp)==NULL || strncmp(hdr,"WARPINTFORMAT001",16)!=0) {
    fprintf(stderr,"\n-ri: %s is not a CFDWARP interpolation file (WARPINTFORMAT001)\n\n",fn); exit(EXIT_FAILURE);
  }
  at=strstr(hdr," numnodes="); if (at) nn=atol(at+10);
  at=strstr(hdr," nd=");       if (at) nd=atol(at+4);
  at=strstr(hdr,"vars_fluid=\"");
  if (at==NULL || nn<=0 || nd!=nd_expect) {
    fprintf(stderr,"\n-ri: %s: numnodes=%ld nd=%ld (want nd=%ld) or no vars_fluid\n\n",fn,nn,nd,nd_expect);
    exit(EXIT_FAILURE);
  }
  for (q=at+12; *q!='\0' && *q!='"'; q++) {
    if (*q!=' ' && !inword) { nv++; inword=1; }
    if (*q==' ') inword=0;
  }
  rec=nv+(nd+1)*nd;
  buf=(double *)malloc(sizeof(double)*rec*nn);
  if ((long)fread(buf,sizeof(double),rec*nn,fp)!=rec*nn) {
    fprintf(stderr,"\n-ri: %s is short: want %ld records of %ld doubles\n\n",fn,nn,rec); exit(EXIT_FAILURE);
  }
  fclose(fp);
  x=(double *)malloc(sizeof(double)*nn*nd);
  for (l=0; l<nn; l++) for (dim=0; dim<nd; dim++) x[l*nd+dim]=buf[l*rec+nv+dim];
  free(buf); free(hdr);
  *n_out=nn;
  return x;
}

/* -relax: f2w.int = prev + RELAX (new - prev) over the fluid variables, positions and
   supports kept; prev is the file staged at the previous exchange, kept as f2w_prev.int.
   The EMField section, if any, is passed on as FLUENT sent it. */
#define XPREV "f2w_prev.int"
static int relax_load(const char *fn, char **raw, long *size, long *hlen, long *nn, long *nv, long *nd) {
  FILE *fp; char *nl, *at, *q; int inword=0;
  fp=fopen(fn,"rb"); if (fp==NULL) return 0;
  fseek(fp,0,SEEK_END); *size=ftell(fp); fseek(fp,0,SEEK_SET);
  *raw=(char *)malloc(*size+1);
  if ((long)fread(*raw,1,*size,fp)!=*size) { fclose(fp); free(*raw); return 0; }
  fclose(fp); (*raw)[*size]='\0';
  nl=memchr(*raw,'\n',*size); if (nl==NULL) { free(*raw); return 0; }
  *hlen=(nl-*raw)+1;
  *nn=0; *nd=0; *nv=0;
  { char save=*nl; *nl='\0';
    at=strstr(*raw," numnodes="); if (at) *nn=atol(at+10);
    at=strstr(*raw," nd=");       if (at) *nd=atol(at+4);
    at=strstr(*raw,"vars_fluid=\"");
    if (at) for (q=at+12; *q!='\0' && *q!='"'; q++) {
      if (*q!=' ' && !inword) { (*nv)++; inword=1; }
      if (*q==' ') inword=0;
    }
    *nl=save; }
  if (*nn<=0 || *nd<=0 || *nv<=0 || *hlen+(*nn)*((*nv)+((*nd)+1)*(*nd))*8>*size) { free(*raw); return 0; }
  return 1;
}
static void relax_staged(void) {
  char *a=NULL, *b=NULL, tmp[64];
  long sa, sb, ha, hb, nna, nnb, nva, nvb, nda, ndb, rec, k, v, d;
  double *pa, *pb;
  int same=0;
  FILE *fp;
  if (!relax_load(XSTAGED,&a,&sa,&ha,&nna,&nva,&nda)) {
    fprintf(stdout,"RELAX: could not parse %s, left as is\n",XSTAGED); return;
  }
  rec=nva+(nda+1)*nda;
  if (relax_load(XPREV,&b,&sb,&hb,&nnb,&nvb,&ndb)) {
    if (nnb==nna && nvb==nva && ndb==nda) {
      double xa, xb;
      same=1;
      for (k=0; k<nna && same; k++) for (d=0; d<nda; d++) {
        memcpy(&xa,a+ha+8*(k*rec+nva+d),8); memcpy(&xb,b+hb+8*(k*rec+nva+d),8);
        if (fabs(xa-xb)>1e-12) { same=0; break; }
      }
    }
    if (same) {
      for (k=0; k<nna; k++) for (v=0; v<nva; v++) {
        pa=(double *)(a+ha+8*(k*rec+v)); pb=(double *)(b+hb+8*(k*rec+v));
        { double va, vb; memcpy(&va,pa,8); memcpy(&vb,pb,8); va=vb+RELAX*(va-vb); memcpy(pa,&va,8); }
      }
      snprintf(tmp,sizeof(tmp),"%s.relaxtmp",XSTAGED);
      fp=fopen(tmp,"wb");
      if (fp==NULL || (long)fwrite(a,1,sa,fp)!=sa || fclose(fp)!=0 || rename(tmp,XSTAGED)!=0) {
        fprintf(stderr,"\nwarp2fluent -exchange -relax: could not rewrite %s\n",XSTAGED);
        free(a); free(b); return;
      }
      fprintf(stdout,"RELAX: f2w.int = prev + %.3f (new - prev), %ld records\n",RELAX,nna);
    } else
      fprintf(stdout,"RELAX: records differ from %s, f2w.int left as FLUENT sent it\n",XPREV);
    free(b);
  } else
    fprintf(stdout,"RELAX: no %s yet (first exchange), f2w.int left as FLUENT sent it\n",XPREV);
  snprintf(tmp,sizeof(tmp),"%s.tmp",XPREV);
  fp=fopen(tmp,"wb");
  if (fp==NULL || (long)fwrite(a,1,sa,fp)!=sa || fclose(fp)!=0 || rename(tmp,XPREV)!=0)
    fprintf(stderr,"\nwarp2fluent -exchange -relax: could not write %s\n",XPREV);
  free(a);
}


int main(int argc, char **argv) {
  FILE *datafile, *meshdata, *fluent_output;
  bool VALIDOPTIONS = TRUE, IS_3D = FALSE, ISREAD_EMFIELD = TRUE;
  char *options, *input, *mesh, *output;
  char **initvar_fluid_names_file = NULL;
  char **initvar_fluid_names_orig = NULL;
  long numvars_fluid_orig;
  double xstation,dx1mean[3],dx2mean[3],dx3mean[3];
  char **initvar_emfield_names_file = NULL;
  int RET;
  options = NULL;
  bool FORMAT001;
  long cnt,cnterror,dim,l_file,l_mesh;
  long numflux_read,numspec_read,numdim_read,numnodes,numfaces,windowis,windowie,iter,numvars_fluid_file;
  long numflux_emfield_read,numdim_emfield_read,numnodes_emfield,numvars_emfield_file;
  double effiter_U,effiter_R,effiter_U_emfield,effiter_R_emfield;
  double tmp_dt,tmp_time,CFL,Lc,dxwarp,dxfluent;
  double *radiusmax2_file,*radiusmax2_emfield_file,thisweight,*weight,thisweight_emfield,*weight_emfield;
  char data_format_str[100], initvar_fluid_str_file[500], initvar_emfield_str_file[500];
  char **allvarnames, **allcnames;
  long numvars_all,numoutside,l_nearest;
  double dist2,dist2min,dist2worst;
  numfaces=0;
  /* numnodes_emfield is only set by the EMField pass of the interpolation file;
     without this it stays uninitialized when the CFDWARP build has no EMField
     module and is then used as a malloc size below */
  numnodes_emfield=0;
  numvars_emfield_file=0;

  input =(char *)malloc(400*sizeof(char));
  mesh =(char *)malloc(400*sizeof(char));
  output =(char *)malloc(400*sizeof(char));
  strcpy(output,XOUTPUT);

  /* Flags of the face-based tool, removed 2026-10-30 (t=2022 post 121).  Each is
     refused with what replaced it, rather than ignored: a flag that silently does
     nothing is how a run ends up not being the run it was meant to be. */
  {
    static const char *gone[][2]={
      {"-o",        "the output is always warp_output.dat, which UDF.c reads by that name"},
      {"-tent",     "the tent weight is always on"},
      {"-link",     "use -linkzone <zone>; K is WARP_LINK_K in UDF.c, 1e10 1/s"},
      {"-cells",    "the cells sent back are found from the mesh: the fluid cells next to -linkzone"},
      {"-zone",     "the outer face of the link layer gets its profiles in the FLUENT BC panel; no ID is needed"},
      {"-clamp",    "P and T are FLUENT's solved cell values, which FLUENT keeps above 1 Pa and 1 K"},
      {"-pfloor",   "P is FLUENT's solved cell value, see -clamp"},
      {"-tfloor",   "T is FLUENT's solved cell value, see -clamp"},
      {"-globaldx", "the support is always measured cell by cell"},
      {"-noudf",    "-exchange never writes the UDFs, the setup call always does"},
      {"-udf",      "-exchange never writes the UDFs, the setup call always does"},
      {"-xchg",     "the exchange directory is always xchg"},
      {"-staged",   "the file Cycle() reads is always f2w.int"},
      {"-timeout",  "the wait is XTIMEOUT, 600 s, at the top of warp2fluent.c"},
      {"-poll",     "the look is every XPOLL, 0.2 s, at the top of warp2fluent.c"},
      {"-mcols",    "the coordinate columns of -m are always detected"},
      {"-linear",   "the link cells always take the tent average (t=2022 post 220)"},
      {"-oneway",   "set WARP_COUPLED 0 by hand in UDF.c and UDF_fluent2warp.c (t=2022 post 220)"},
    };
    long g;
    for (cnt=1; cnt<argc; cnt++)
      for (g=0; g<(long)(sizeof(gone)/sizeof(gone[0])); g++)
        if (strcmp(argv[cnt],gone[g][0])==0) {
          fprintf(stderr,"\n\nwarp2fluent: %s was removed: %s.\n"
                         "Drop it from the call. The flags are -ii -m -linkzone -interval -fluentspecies\n"
                         "-transient -uds -psi -ri on the setup call, and -exchange [-relax a] in Cycle().\n\n",
                  gone[g][0],gone[g][1]);
          exit (EXIT_FAILURE);
        }
  }
  for (cnt=1; cnt<argc; cnt++) {
    if (strcmp(argv[cnt],"-exchange")==0)  { EXCHANGE=1;  argv[cnt]=(char *)""; }
    if (strcmp(argv[cnt],"-transient")==0) { TRANSIENT=1; argv[cnt]=(char *)""; }
  }
  for (cnt=1; cnt<argc-1; cnt++) {
    if (strcmp(argv[cnt],"-ri")==0) {
      if (snprintf(RIFILE,sizeof(RIFILE),"%s",argv[cnt+1])>=(int)sizeof(RIFILE)) {
        fprintf(stderr,"\n\n-ri file name too long\n\n"); exit (EXIT_FAILURE);
      }
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
    if (strcmp(argv[cnt],"-relax")==0) {
      RELAX=atof(argv[cnt+1]);
      if (!(RELAX>0.0 && RELAX<=1.0)) {
        fprintf(stderr,"\n\n-relax takes a weight 0 < a <= 1, got %s\n\n",argv[cnt+1]); exit (EXIT_FAILURE);
      }
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
  }
  /* A transient exchange is one per time step unless asked otherwise; a steady
     one is every 20 iterations. -interval overrides either. */
  if (TRANSIENT) XINTERVAL=1;
  for (cnt=1; cnt<argc-1; cnt++) {
    if (strcmp(argv[cnt],"-linkzone")==0) {
      LINKZONE=atoi(argv[cnt+1]);
      if (LINKZONE<=0) {
        fprintf(stderr,"\n\n-linkzone must be the positive FLUENT cell zone ID of the link layer, got %s\n\n",argv[cnt+1]);
        exit (EXIT_FAILURE);
      }
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
    if (strcmp(argv[cnt],"-interval")==0) {
      XINTERVAL=atoi(argv[cnt+1]);
      if (XINTERVAL<=0) {
        fprintf(stderr,"\n\n-interval must be a positive number of FLUENT %s, got %s\n\n",
                TRANSIENT?"time steps":"iterations",argv[cnt+1]);
        exit (EXIT_FAILURE);
      }
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
    if (strcmp(argv[cnt],"-fluentspecies")==0) {
      if (snprintf(FLSPEC,sizeof(FLSPEC),"%s",argv[cnt+1])>=(int)sizeof(FLSPEC)) {
        fprintf(stderr,"\n\n-fluentspecies list is too long\n\n");
        exit (EXIT_FAILURE);
      }
      if (FLSPEC[0]=='\0') {
        fprintf(stderr,"\n\n-fluentspecies was given an empty list\n\n");
        exit (EXIT_FAILURE);
      }
      parse_fluentspecies();
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
    if (strcmp(argv[cnt],"-uds")==0) {
      if (snprintf(UDSLIST,sizeof(UDSLIST),"%s",argv[cnt+1])>=(int)sizeof(UDSLIST) || UDSLIST[0]=='\0') {
        fprintf(stderr,"\n\n-uds needs a comma-separated list of CFDWARP variables, or none\n\n");
        exit (EXIT_FAILURE);
      }
      UDSGIVEN=1;
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
    if (strcmp(argv[cnt],"-psi")==0) {
      if (strcmp(argv[cnt+1],"omega")==0) PSIEPS=0;
      else if (strcmp(argv[cnt+1],"epsilon")==0) PSIEPS=1;
      else {
        fprintf(stderr,"\n\n-psi must be omega (CFDWARP TURBMODEL_KOMEGA*) or epsilon (TURBMODEL_KEPSILON),"
                       " got %s\n\n",argv[cnt+1]);
        exit (EXIT_FAILURE);
      }
      argv[cnt]=(char *)""; argv[cnt+1]=(char *)"";
    }
  }
  if (EXCHANGE && RIFILE[0]!='\0') {
    fprintf(stderr,"\n\n-ri shapes the generated UDF_fluent2warp.c: give it on the setup call, not on -exchange.\n\n");
    exit (EXIT_FAILURE);
  }
  if (!EXCHANGE && RELAX<1.0) {
    fprintf(stderr,"\n\n-relax acts on the answer -exchange stages: give it on the -exchange call.\n\n");
    exit (EXIT_FAILURE);
  }
  if (EXCHANGE && (LINKZONE>0 || FLSPEC[0]!='\0'))
    fprintf(stdout,"NOTE: -linkzone/-interval/-fluentspecies only shape the generated UDFs, and\n"
                   "      -exchange does not write them.\n");

  if (process_flag_string(argc, argv, "-ii", &input)!=2) {
    if (EXCHANGE) strcpy(input,"w2f.int"); else VALIDOPTIONS=FALSE;
  }
  if (process_flag_string(argc, argv, "-m", &mesh)!=2) {
    if (EXCHANGE) {
      /* the name the setup call recorded; fluent_bdry.mesh for a folder set up
         by an older warp2fluent, which wrote no warp2fluent.setup */
      FILE *fs=fopen(XSETUP,"r");
      char line[460];
      strcpy(mesh,"fluent_bdry.mesh");
      if (fs!=NULL) {
        while (fgets(line,sizeof(line),fs)!=NULL) {
          size_t len;
          if (strncmp(line,"mesh ",5)!=0) continue;
          len=strlen(line);
          while (len>0 && (line[len-1]=='\n' || line[len-1]=='\r')) line[--len]='\0';
          if (len>5 && len-5<400) strcpy(mesh,line+5);
        }
        fclose(fs);
      } else {
        fprintf(stdout,"NOTE: no %s (setup call of an older warp2fluent): -exchange reads\n"
                       "      the link-cell centres from fluent_bdry.mesh.\n",XSETUP);
      }
    } else VALIDOPTIONS=FALSE;
  }
  if (!EXCHANGE && LINKZONE<=0) VALIDOPTIONS=FALSE;

  if (!VALIDOPTIONS) {
    fprintf (stderr, "\nPROBLEM WITH FLAGS\n\n"
             "warp2fluent couples CFDWARP to FLUENT through a link layer: one layer of\n"
             "FLUENT cells (a cell zone of its own) centred on the CFDWARP node plane that\n"
             "writes the interpolation file, held to CFDWARP's state by penalty sources.\n"
             "FLUENT's first solved cells, next to the link layer, are centred on the\n"
             "CFDWARP plane that reads FLUENT's answer. FLUENT must be density-based.\n\n"
             "SETUP CALL, once, in the directory FLUENT starts from:\n"
             "  ./warp2fluent -ii seed.int -m fluent_bdry.mesh -linkzone 8 [-interval 40]\n"
             "                [-fluentspecies n,o2,o,no,n2] [-transient]\n"
             "                [-uds Tv,Te,phi | none] [-psi omega|epsilon] [-ri read.int]\n"
             "writes warp_output.dat, UDF.c, UDF_fluent2warp.c and warp2fluent.setup\n"
             "(the -m name, for -exchange).\n\n"
             "Flag            Arg                                   Required?\n"
             "--------------------------------------------------------------------\n"
             "-ii             CFDWARP interpolation file, link plane  YES\n"
             "-m              FLUENT link-cell centres                YES\n"
             "-linkzone       FLUENT cell zone ID of the link layer   YES\n"
             "-interval       FLUENT iterations (time steps with      NO, 20 (1)\n"
             "                -transient) per exchange\n"
             "-fluentspecies  FLUENT species, see below               if CFDWARP has\n"
             "                                                        2+ species\n"
             "-transient      transient FLUENT run                    NO\n"
             "-uds            CFDWARP variables carried by FLUENT     NO, all of them\n"
             "                user-defined scalars 0, 1, ... or none\n"
             "-psi            omega or epsilon: what CFDWARP's psi is NO, omega\n"
             "-ri             CFDWARP read nodes (interpolation file  NO: records at\n"
             "                written on them): FLUENT sends its      cell centroids\n"
             "                state AT them, cell value + gradient\n"
             "-relax a        exchange call: f2w.int = prev +         NO, 1\n"
             "                a (new - prev)\n"
             "--------------------------------------------------------------------\n"
             "Variables beyond velocity, P, T and the species are exchanged too: k with\n"
             "FLUENT's k, psi with its omega (or epsilon), and any other (Tv, Te, phi, ...)\n"
             "with a FLUENT user-defined scalar, in file order unless -uds says otherwise,\n"
             "eg -uds Te,phi. Where FLUENT does not solve one of them, CFDWARP gets T back\n"
             "for Tv and Te and its own value for the rest; with none of the EMField ones,\n"
             "no EMField section is sent and CFDWARP keeps its own.\n"
             "--------------------------------------------------------------------\n"
             "-fluentspecies lists the species in the order the FLUENT mixture material\n"
             "lists them, bulk species last, spelled as FLUENT spells them, eg\n"
             "  -fluentspecies n,o2,o,no,n2\n"
             "Every CFDWARP species must be in the list. One FLUENT does not carry at all\n"
             "is given as name=value and reaches CFDWARP at that fixed mass fraction, eg\n"
             "  -fluentspecies nh3,n2=1e-6\n"
             "for FLUENT running pure NH3 against a CFDWARP NH3/N2 mixture: if only one\n"
             "species is left, FLUENT is taken to solve no species equation and that\n"
             "species gets 1 minus the fixed ones.\n"
             "--------------------------------------------------------------------\n"
             "-m takes the link-cell centres, one point per line, bare or as FLUENT's\n"
             "File -> Export -> Solution Data, ASCII, Cell-Centered, of the link zone.\n"
             "--------------------------------------------------------------------\n"
             "EXCHANGE CALL, in Cycle(), once per exchange:\n"
             "  WriteInterpolationFileZone(\"w2f.int\", ie-1,js, ie-1,je);\n"
             "  system(\"./warp2fluent -exchange\");      (or -exchange -relax 0.5)\n"
             "  ReadInterpolationFileZone(\"f2w.int\", ie,js, ie,je);\n"
             "It publishes w2f.int as xchg/w2f.<n>.int, converts it to warp_output.dat on\n"
             "the -m points of the setup call, waits for FLUENT's answer and stages it as\n"
             "f2w.int. The call is the same for a steady and a transient run: when either\n"
             "side is transient it checks, every exchange, that the two codes are at the\n"
             "same physical time and dt, and says so in xchg/warp2fluent.<n>.log.\n\n");
    exit (EXIT_FAILURE);
  }
  RET = find_remaining_options ( argc, argv, &options );
  if ( RET >= 1 ) {
    fprintf ( stderr, "\n\nThe following command line options could not be processed: %s\n\n", options );
    exit (EXIT_FAILURE);
  }
  else {
    /* Step 1 of the rendezvous, and it has to come before the file is opened:
       it renames the payload into the exchange directory and rewrites input to
       name it there. The handler is registered first so that every exit path
       from here on, including the exit(EXIT_FAILURE) two lines below, removes
       the staged file and stops CFDWARP rather than letting it re-read the
       previous exchange's answer. */
    if (EXCHANGE) {
      atexit(xchg_atexit);
      xchg_begin(input,400);
    }
    datafile = fopen(input, "r");
    if (datafile==NULL) {
      fprintf ( stderr, "\n\nThe following input file could not be found: %s\n\n", input );
      exit (EXIT_FAILURE);
    }
    meshdata = fopen(mesh, "r");
    if (meshdata==NULL) {
      fprintf ( stderr, "\n\nThe following input file could not be found: %s\n\n", mesh );
      exit (EXIT_FAILURE);
    }
  }

  // Do the fluid properties first. This would include Tv and Te last if plasma

  for (cnt=0; cnt<16; cnt++){
    if (fscanf(datafile,"%c",&(data_format_str[cnt]))!=1) {
      fprintf ( stderr,"Problem with fscanf when reading CFDWARP datafile.");
    }
  }

  data_format_str[16]=EOS;
  fprintf ( stdout, "Reading CFDWARP data file...");
  FORMAT001=FALSE;  
  if (strcmp("WARPINTFORMAT001",data_format_str)==0) {
    FORMAT001=TRUE;
  }
  fprintf ( stdout, "done.\n");

  if (FORMAT001) {
    if (fscanf(datafile," numnodes=%ld nf=%ld nd=%ld ns=%ld windowis=%ld windowie=%ld iter=%ld effiter_U=%lg effiter_R=%lg CFL=%lg time=%lg dt=%lg vars_fluid=\"%[^\"]\" vars_emfield=\"%[^\"]\"%*[^\n]",
        &numnodes,&numflux_read,&numdim_read,&numspec_read,&windowis,&windowie,
        &iter,&effiter_U,&effiter_R,&CFL,&tmp_time,&tmp_dt,initvar_fluid_str_file,initvar_emfield_str_file)!=14) fprintf(stderr,"Problem with fscanf in CFDWARP input file preamble.");
    /* kept for the -transient clock check in xchg_finish(), which runs long
       after this file has been closed */
    XWARPTIME=tmp_time; XWARPDT=tmp_dt; XCLOCKOK=1;

    fgetc(datafile);
  } else {
    fprintf ( stderr,"Interpolation file format unknown.");
  }
  find_words_from_string(initvar_fluid_str_file, " ", &initvar_fluid_names_file, &numvars_fluid_file);
  find_words_from_string(initvar_emfield_str_file, " ", &initvar_emfield_names_file, &numvars_emfield_file);
  for (cnt = 0; cnt < numvars_emfield_file; cnt++){
    if (strcmp(initvar_emfield_names_file[cnt],"NONE")==0){
      numvars_emfield_file=0;
      ISREAD_EMFIELD=FALSE;
    }
  }

  double (*initvar_fluid_file)[numvars_fluid_file] = malloc(numnodes*(numvars_fluid_file)*sizeof(double));
  if (numdim_read>2) IS_3D = TRUE;

  // Keep an untouched copy of the CFDWARP names: the reverse UDF has to reproduce
  // the vars_fluid string byte for byte, so it cannot use the renamed ones below.
  find_words_from_string(initvar_fluid_str_file, " ", &initvar_fluid_names_orig, &numvars_fluid_orig);

  // Rename the velocity components here from "V[i]" to make it easier to parse in the FLUENT UDF
  strcpy(initvar_fluid_names_file[0], "V_X");
  strcpy(initvar_fluid_names_file[1], "V_Y");
  if (IS_3D) strcpy(initvar_fluid_names_file[2], "V_Z");

  typedef double dim_t[numdim_read];
  dim_t *dx1_file,*dx2_file,*dx3_file,*x_file,*x_mesh;

  x_file=(dim_t *)malloc(numnodes*sizeof(dim_t));
  dx1_file=(dim_t *)malloc(numnodes*sizeof(dim_t));
  dx2_file=(dim_t *)malloc(numnodes*sizeof(dim_t));
  dx3_file=(dim_t *)malloc(numnodes*sizeof(dim_t));
  radiusmax2_file=(double *)malloc(numnodes*sizeof(double));
  
  for (l_file=0; l_file<numnodes; l_file++){
    cnterror=0;
    if (fread(initvar_fluid_file[l_file], (numvars_fluid_file)*sizeof(double), 1, datafile)!=1) cnterror++;
    if (fread(x_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    if (fread(dx1_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    if (fread(dx2_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    if (IS_3D) {
        if (fread(dx3_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    } else {
      for (dim=0; dim<numdim_read; dim++) dx3_file[l_file][dim]=0.0;
    }
    if (cnterror>0) fprintf ( stderr,"Could not read all data properly.");
    radiusmax2_file[l_file]=0.0e0;
    for (dim=0; dim<numdim_read; dim++){
      radiusmax2_file[l_file]+=sqr(fabs(dx1_file[l_file][dim])
                                  +fabs(dx2_file[l_file][dim])
                                  +fabs(dx3_file[l_file][dim]));
    }
    radiusmax2_file[l_file]*=1.1;
  }

  // Next, do the EMFIELD properties if any (phi)
  // Note that the EMFIELD part might have a different number of nodes if some fluid regions have been cut,
  // but fluid and EMFIELD properties (phi) will be interpolated to a single FLUENT bdry mesh

  if (ISREAD_EMFIELD){
    for (cnt=0; cnt<16; cnt++){
      if (fscanf(datafile,"%c",&(data_format_str[cnt]))!=1){
        fprintf( stderr,"Problem with fscanf in emfield part of interpolation file.");
      }
    }
    data_format_str[16]=EOS;
    FORMAT001=FALSE;  
    if (strcmp("WARPINTFORMAT001",data_format_str)==0) {
      FORMAT001=TRUE;
    }

    if (FORMAT001) {
      if (fscanf(datafile," numnodes_emfield=%ld nfe=%ld nd=%ld Lc=%lg effiter_U_emfield=%lg effiter_R_emfield=%lg%*[^\n]",
              &numnodes_emfield,&numflux_emfield_read,&numdim_emfield_read,&Lc,&effiter_U_emfield,&effiter_R_emfield)!=6){
              fprintf ( stderr,"Problem reading emfield preambule in interpolation file.");
      }
      fgetc(datafile);
    } else {
      fprintf( stderr,"Interpolation file format unknown for EMfield variables.");
    }
  }

  double (*initvar_emfield_file)[numvars_emfield_file] = malloc(numnodes_emfield*numvars_emfield_file*sizeof(double));

  dim_t *dx1_emfield_file,*dx2_emfield_file,*dx3_emfield_file,*x_emfield_file;

  x_emfield_file=(dim_t *)malloc(numnodes_emfield*sizeof(dim_t));
  dx1_emfield_file=(dim_t *)malloc(numnodes_emfield*sizeof(dim_t));
  dx2_emfield_file=(dim_t *)malloc(numnodes_emfield*sizeof(dim_t));
  dx3_emfield_file=(dim_t *)malloc(numnodes_emfield*sizeof(dim_t));
  radiusmax2_emfield_file=(double *)malloc(numnodes_emfield*sizeof(double));

  if (ISREAD_EMFIELD) {
    for (l_file=0; l_file<numnodes_emfield; l_file++){
      cnterror=0;
      if (fread(initvar_emfield_file[l_file], numvars_emfield_file*sizeof(double), 1, datafile)!=1) cnterror++;
    if (fread(x_emfield_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    if (fread(dx1_emfield_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    if (fread(dx2_emfield_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    if (IS_3D) {
        if (fread(dx3_emfield_file[l_file], sizeof(dim_t), 1, datafile)!=1) cnterror++;
    } else {
      for (dim=0; dim<numdim_emfield_read; dim++) dx3_emfield_file[l_file][dim]=0.0;
    }
    if (cnterror>0) fprintf ( stderr,"Could not read all data properly.");
    radiusmax2_emfield_file[l_file]=0.0e0;
    for (dim=0; dim<numdim_emfield_read; dim++){
      radiusmax2_emfield_file[l_file]+=sqr(fabs(dx1_emfield_file[l_file][dim])
                                  +fabs(dx2_emfield_file[l_file][dim])
                                  +fabs(dx3_emfield_file[l_file][dim]));
    }
    radiusmax2_emfield_file[l_file]*=1.1;
    }
  }

  // Print some output to screen to verify

  printf("Dimensions = %ld\n",numdim_read);
  printf("Number of fluid variables = %ld\n",numvars_fluid_file);
  printf("Number of emfield variables = %ld\n",numvars_emfield_file);
  printf("Fluid variables = ");
  for (cnt = 0; cnt < numvars_fluid_file; cnt++) printf("%s ",initvar_fluid_names_file[cnt]);
  printf("\n");
  printf("EMField variables = ");
  for (cnt = 0; cnt < numvars_emfield_file; cnt++) printf("%s ",initvar_emfield_names_file[cnt]);
  printf("\n");

  /* -fluentspecies against the CFDWARP species, before anything is written.  Not
     needed on an -exchange call, which writes no UDF. */
  if (!EXCHANGE) {
    long nwarp=0, l, e;
    for (cnt=0; cnt<numvars_fluid_file; cnt++) if (strncmp(initvar_fluid_names_file[cnt],"w_",2)==0) nwarp++;
    if (nwarp>1 && FLSPEC[0]=='\0') {
      fprintf(stderr,"\n\nCFDWARP carries %ld species, so -fluentspecies is needed: the FLUENT mixture\n"
                     "species in FLUENT's order, bulk last, eg -fluentspecies n,o2,o,no,n2. Read the\n"
                     "order with /define/materials/list-properties <mixture>. Nothing was written.\n\n",nwarp);
      exit (EXIT_FAILURE);
    }
    if (nwarp>1) {
      for (cnt=0; cnt<numvars_fluid_file; cnt++) {
        if (strncmp(initvar_fluid_names_file[cnt],"w_",2)!=0) continue;
        if (fluent_species_entry(initvar_fluid_names_file[cnt])<0) {
          fprintf(stderr,"\n\n-fluentspecies \"%s\" does not name the CFDWARP species %s. Every\n"
                         "CFDWARP species must be listed: spelled as FLUENT spells it if FLUENT carries\n"
                         "it, or as name=value if it does not. Nothing was written.\n\n",
                  FLSPEC,initvar_fluid_names_file[cnt]);
          exit (EXIT_FAILURE);
        }
      }
      if (FLSPEC_NFL==0) {
        fprintf(stderr,"\n\n-fluentspecies \"%s\" gives every species a fixed value, which leaves FLUENT\n"
                       "with no species at all. Nothing was written.\n\n",FLSPEC);
        exit (EXIT_FAILURE);
      }
      for (l=0; l<FLS_N; l++) {
        e=-1;
        for (cnt=0; cnt<numvars_fluid_file; cnt++)
          if (strncmp(initvar_fluid_names_file[cnt],"w_",2)==0 && fluent_species_entry(initvar_fluid_names_file[cnt])==l) e=cnt;
        if (e>=0) continue;
        if (FLS_FIXED[l]) {
          fprintf(stderr,"\n\n-fluentspecies gives %s a fixed value, but CFDWARP has no species %s.\n\n",
                  FLS_NAME[l],FLS_NAME[l]);
          exit (EXIT_FAILURE);
        }
        fprintf(stdout,"NOTE: FLUENT species %s is not a CFDWARP species; it only holds a place in the\n"
                       "      FLUENT order and is neither sent nor sourced.\n",FLS_NAME[l]);
      }
    } else if (FLSPEC[0]!='\0')
      fprintf(stdout,"NOTE: CFDWARP carries one species, so -fluentspecies is not used.\n");
  }

  // Parse FLUENT inputs

  fluent_output = fopen(output, "w");
  if (!fluent_output) {
    fprintf(stderr, "Could not open FLUENT output file %s for writing\n", output);
    return 1;
  }

  fprintf ( stdout, "Reading FLUENT boundary mesh face data...");
  double *x_mesh_flat;
  x_mesh_flat=read_fluent_bdry_mesh(mesh, numdim_read, &numfaces);
  if (!EXCHANGE) {
    FILE *fs=fopen(XSETUP,"w");
    if (fs==NULL || fprintf(fs,"mesh %s\n",mesh)<0 || fclose(fs)!=0) {
      fprintf(stderr,"\n\nCould not write %s, which tells -exchange the -m file name.\n\n",XSETUP);
      exit (EXIT_FAILURE);
    }
  }
  x_mesh=(dim_t *)malloc(numfaces*sizeof(dim_t));
  for (l_mesh = 0; l_mesh < numfaces; l_mesh++)
    for (dim = 0; dim < numdim_read; dim++) x_mesh[l_mesh][dim]=x_mesh_flat[l_mesh*numdim_read+dim];
  free(x_mesh_flat);
  printf("  %ld FLUENT face centers read...",numfaces);
  fprintf ( stdout, "done.\n");

  // Interpolate to FLUENT mesh
  // FLUID
  double (*interpolated_vars)[numvars_fluid_file] = calloc(numfaces, sizeof(*interpolated_vars));
  weight=(double *)malloc(sizeof(double)*numfaces);
  for (l_mesh = 0; l_mesh < numfaces; l_mesh++) weight[l_mesh]=0.0;
  fprintf ( stdout, "Interpolating values from CFDWARP to FLUENT face centers...");
  for (l_file = 0; l_file < numnodes; l_file++) {  
    for (l_mesh = 0; l_mesh < numfaces; l_mesh++) {
      find_interpolation_weight(x_mesh[l_mesh], x_file[l_file], dx1_file[l_file], dx2_file[l_file], dx3_file[l_file], numdim_read, radiusmax2_file[l_file], &thisweight);
      if (thisweight>1e-99) {
        weight[l_mesh]+=thisweight;
        for (cnt=0; cnt<numvars_fluid_file; cnt++) {
          interpolated_vars[l_mesh][cnt]+=thisweight*initvar_fluid_file[l_file][cnt];
        }
      }
    } 
  }

  // EMFIELD 
  double (*interpolated_emfield_vars)[numvars_emfield_file] = calloc(numfaces, sizeof(*interpolated_emfield_vars));
  weight_emfield=(double *)malloc(sizeof(double)*numfaces);
  for (l_mesh = 0; l_mesh < numfaces; l_mesh++) weight_emfield[l_mesh]=0.0;
  if (ISREAD_EMFIELD) {
    for (l_file = 0; l_file < numnodes_emfield; l_file++) {  
      for (l_mesh = 0; l_mesh < numfaces; l_mesh++) {
        find_interpolation_weight(x_mesh[l_mesh], x_emfield_file[l_file], dx1_emfield_file[l_file], dx2_emfield_file[l_file], dx3_emfield_file[l_file], numdim_emfield_read, radiusmax2_emfield_file[l_file], &thisweight_emfield);
        if (thisweight_emfield>1e-99) {
          weight_emfield[l_mesh]+=thisweight_emfield;
          for (cnt=0; cnt<numvars_emfield_file; cnt++) {
            interpolated_emfield_vars[l_mesh][cnt]+=thisweight_emfield*initvar_emfield_file[l_file][cnt];
          }
        }
      } 
    }
  }

  // Write to output
  // Every line carries the same number of columns: the coordinates, then all fluid variables, then all EMField variables
  numoutside=0;
  dist2worst=0.0;
  for (l_mesh = 0; l_mesh < numfaces; l_mesh++) {
    if (IS_3D) {
      fprintf(fluent_output,"%.16E %.16E %.16E ",x_mesh[l_mesh][0],x_mesh[l_mesh][1],x_mesh[l_mesh][2]);
    } else {
      fprintf(fluent_output,"%.16E %.16E ",x_mesh[l_mesh][0],x_mesh[l_mesh][1]);
    }
    if (weight[l_mesh]>1e-99){
      for (cnt=0; cnt<numvars_fluid_file; cnt++)
        interpolated_vars[l_mesh][cnt]=interpolated_vars[l_mesh][cnt]/weight[l_mesh];
      for (cnt=0; cnt<numvars_fluid_file; cnt++) {
        fprintf(fluent_output,"%.16E ",interpolated_vars[l_mesh][cnt]);
      }
    } else {
      numoutside++;
      l_nearest=0;
      dist2min=-1.0;
      for (l_file=0; l_file<numnodes; l_file++){
        dist2=0.0;
        for (dim=0; dim<numdim_read; dim++) dist2+=sqr(x_mesh[l_mesh][dim]-x_file[l_file][dim]);
        if (dist2min<0.0 || dist2<dist2min) {
          dist2min=dist2;
          l_nearest=l_file;
        }
      }
      if (dist2min>dist2worst) dist2worst=dist2min;
      for (cnt=0; cnt<numvars_fluid_file; cnt++) {
        interpolated_vars[l_mesh][cnt]=initvar_fluid_file[l_nearest][cnt];
        fprintf(fluent_output,"%.16E ",interpolated_vars[l_mesh][cnt]);
      }
    }
    if (weight_emfield[l_mesh]>1e-99){
      for (cnt=0; cnt<numvars_emfield_file; cnt++) {
        interpolated_emfield_vars[l_mesh][cnt]=interpolated_emfield_vars[l_mesh][cnt]/weight_emfield[l_mesh];
        fprintf(fluent_output,"%.16E ",interpolated_emfield_vars[l_mesh][cnt]);
      }
    } else {
      l_nearest=0;
      dist2min=-1.0;
      for (l_file=0; l_file<numnodes_emfield; l_file++){
        dist2=0.0;
        for (dim=0; dim<numdim_emfield_read; dim++) dist2+=sqr(x_mesh[l_mesh][dim]-x_emfield_file[l_file][dim]);
        if (dist2min<0.0 || dist2<dist2min) {
          dist2min=dist2;
          l_nearest=l_file;
        }
      }
      for (cnt=0; cnt<numvars_emfield_file; cnt++) {
        interpolated_emfield_vars[l_mesh][cnt]=initvar_emfield_file[l_nearest][cnt];
        fprintf(fluent_output,"%.16E ",interpolated_emfield_vars[l_mesh][cnt]);
      }
    }
    fprintf(fluent_output,"\n");
  }
  fprintf ( stdout, "done.\n");
  if (numoutside>0) {
    fprintf ( stdout, "WARNING: %ld of the %ld FLUENT faces lie outside the CFDWARP domain and were\n"
                      "         given the values of the nearest CFDWARP node instead (worst gap %E m).\n"
                      "         Check that the FLUENT boundary is covered by the CFDWARP zone.\n",
              numoutside,numfaces,sqrt(dist2worst));
  }

  // Write Fluent UDF
  numvars_all=numvars_fluid_file+numvars_emfield_file;
  allvarnames=(char **)malloc(numvars_all*sizeof(char *));
  allcnames=(char **)malloc(numvars_all*sizeof(char *));
  for (cnt=0; cnt<numvars_fluid_file; cnt++) allvarnames[cnt]=initvar_fluid_names_file[cnt];
  for (cnt=0; cnt<numvars_emfield_file; cnt++) allvarnames[numvars_fluid_file+cnt]=initvar_emfield_names_file[cnt];
  for (cnt=0; cnt<numvars_all; cnt++) allcnames[cnt]=(char *)malloc(PROFILENAMELENGTH*sizeof(char));
  find_profile_names(allvarnames,numvars_all,allcnames);
  classify_extra_vars(allvarnames,numvars_fluid_file,numvars_all);
  if (XNEXTRA>0 && !EXCHANGE) {
    fprintf ( stdout, "Variables beyond velocity, P, T and the species:\n");
    for (cnt=0; cnt<numvars_all; cnt++) {
      if (XKIND[cnt]==XK_K || XKIND[cnt]==XK_PSI)
        fprintf ( stdout, "  %-8s <-> FLUENT %s (%s), source %s\n", allvarnames[cnt], xturb_acc(XKIND[cnt]),
                  xturb_eqn(XKIND[cnt]), xturb_src(XKIND[cnt]));
      else if (XKIND[cnt]==XK_UDS && XUDS[cnt]>=0)
        fprintf ( stdout, "  %-8s <-> FLUENT User Scalar %ld, source link_%s\n", allvarnames[cnt], XUDS[cnt], allcnames[cnt]);
      else if (XKIND[cnt]==XK_UDS)
        fprintf ( stdout, "  %-8s     not exchanged with FLUENT (not in -uds)\n", allvarnames[cnt]);
    }
  }

  if (EXCHANGE) {
    fprintf ( stdout, "Not writing UDF.c: an exchange only converts. The UDF FLUENT compiled is\n"
                      "unchanged by an exchange; the setup call writes it.\n");
  } else {
    fprintf ( stdout, "Writing FLUENT UDF...");
    write_udf_file("UDF.c",allvarnames,allcnames,numvars_all,numdim_read,output,numfaces);
    fprintf ( stdout, "done.\n");
  }

  // UDF that has FLUENT write a CFDWARP interpolation file
  xstation=0.0;
  for (dim=0; dim<numdim_read; dim++){ dx1mean[dim]=0.0; dx2mean[dim]=0.0; dx3mean[dim]=0.0; }
  for (l_file=0; l_file<numnodes; l_file++){
    xstation+=x_file[l_file][0];
    for (dim=0; dim<numdim_read; dim++){
      dx1mean[dim]+=dx1_file[l_file][dim];
      dx2mean[dim]+=dx2_file[l_file][dim];
      dx3mean[dim]+=dx3_file[l_file][dim];
    }
  }
  if (numnodes>0){
    xstation/=(double)numnodes;
    for (dim=0; dim<numdim_read; dim++){ dx1mean[dim]/=(double)numnodes; dx2mean[dim]/=(double)numnodes;
                                         dx3mean[dim]/=(double)numnodes; }
  }
  dxwarp=mesh_mean_spacing((const double *)x_file,numnodes,numdim_read);
  dxfluent=mesh_mean_spacing((const double *)x_mesh,numfaces,numdim_read);
  fprintf ( stdout, "Interface spacing: CFDWARP %E m, FLUENT %E m.\n",dxwarp,dxfluent);
  WSEED_N=numnodes;
  WSEED=(double *)malloc(sizeof(double)*(numnodes>0?numnodes:1)*numdim_read*(numdim_read+1));
  for (l_file=0; l_file<numnodes; l_file++){
    for (dim=0; dim<numdim_read; dim++){
      WSEED[l_file*numdim_read*(numdim_read+1)+dim]=x_file[l_file][dim];
      WSEED[l_file*numdim_read*(numdim_read+1)+1*numdim_read+dim]=dx1_file[l_file][dim];
      WSEED[l_file*numdim_read*(numdim_read+1)+2*numdim_read+dim]=dx2_file[l_file][dim];
      if (numdim_read>2) WSEED[l_file*numdim_read*(numdim_read+1)+3*numdim_read+dim]=dx3_file[l_file][dim];
    }
  }
  {
    /* FLUENT link-cell centres that ARE CFDWARP nodes (a matched link): then every
       link cell takes one node's state exactly and the warning below is moot. */
    long l_mesh, nmatch=0;
    double d2, d2min;
    for (l_mesh=0; l_mesh<numfaces; l_mesh++){
      d2min=1e99;
      for (l_file=0; l_file<numnodes; l_file++){
        d2=0.0;
        for (dim=0; dim<numdim_read; dim++) d2+=sqr(x_mesh[l_mesh][dim]-x_file[l_file][dim]);
        if (d2<d2min) d2min=d2;
      }
      if (sqrt(d2min)<1e-6*dxwarp) nmatch++;
    }
    MATCHED=(numfaces>0 && nmatch==numfaces);
    if (MATCHED)
      fprintf ( stdout, "Every one of the %ld FLUENT link-cell centres is a CFDWARP node (within 1e-6 of\n"
                        "the CFDWARP spacing): each link cell takes that node's state exactly.\n",numfaces);
  }
  if (dxfluent>=dxwarp && !MATCHED)
    fprintf ( stdout, "WARNING: the FLUENT interface mesh is not finer than the CFDWARP one, so no\n"
                      "         dx1/dx2 can both cover every CFDWARP node and stay clear of its\n"
                      "         neighbours. The zone read is then a smoother and the CFDWARP\n"
                      "         residual will not settle; judge the coupling on the interface\n"
                      "         movement per exchange instead.\n");
  if (!EXCHANGE && RIFILE[0]!='\0') {
    RN_X=read_int_positions(RIFILE,numdim_read,&RN_N);
    fprintf ( stdout, "-ri: %ld CFDWARP read nodes from %s: FLUENT will send its state at them.\n",RN_N,RIFILE);
  }
  if (!EXCHANGE) {
    fprintf ( stdout, "Writing FLUENT-to-CFDWARP UDF...");
    write_fluent2warp_udf_file("UDF_fluent2warp.c",initvar_fluid_str_file,initvar_fluid_names_orig,
                               numvars_fluid_file,numdim_read,numspec_read,xstation,dx1mean,dx2mean,
                               dx3mean,
                               numflux_read,windowis,windowie,iter,effiter_U,effiter_R,CFL,
                               dxwarp,dxfluent,numfaces,
                               initvar_emfield_names_file,numvars_emfield_file,initvar_emfield_str_file,
                               ISREAD_EMFIELD?numflux_emfield_read:0,ISREAD_EMFIELD?Lc:1.0,
                               ISREAD_EMFIELD?effiter_U_emfield:0.0,ISREAD_EMFIELD?effiter_R_emfield:0.0);
    fprintf ( stdout, "done.\n");
  }

  fprintf ( stdout, "\nFLUENT profile names, for the outer face of the link layer:\n");
  for (cnt=0; cnt<numvars_all; cnt++) {
    fprintf ( stdout, "  %-20s -> %s_profile\n", allvarnames[cnt], allcnames[cnt]);
  }
  fprintf ( stdout, "\nThe interpolated data file, UDF.c and UDF_fluent2warp.c were written to the\n"
                    "directory warp2fluent was RUN from, not to the one holding the executable.\n"
                    "Both absolute paths baked into UDF.c are frozen at that directory, so run\n"
                    "warp2fluent in the folder FLUENT starts from and load the UDF.c it wrote\n"
                    "there. Loading a UDF.c generated in some other folder is not caught by\n"
                    "FLUENT and is reported only by the banner warp_load() prints.\n");

  for (cnt=0; cnt<numvars_all; cnt++) free(allcnames[cnt]);
  free(allcnames);
  free(allvarnames);

  fclose(datafile);
  fclose(meshdata);
  fclose(fluent_output);

  if (EXCHANGE) xchg_finish();

  free(input);
  free(mesh);
  free(output);
	free(options);
  free(initvar_fluid_file);
  free(initvar_emfield_file);
  free(interpolated_vars);
  free(interpolated_emfield_vars);
  free(x_file);
  free(x_emfield_file);
  free(x_mesh);
  free(dx1_file);
  free(dx1_emfield_file);
  free(dx2_file);
  free(dx2_emfield_file);
  free(dx3_file);
  free(dx3_emfield_file);
  free(weight);
  free(weight_emfield);
  for (int i = 0; i < numvars_fluid_file; i++) free(initvar_fluid_names_file[i]);
  free(initvar_fluid_names_file);
  for (int i = 0; i < numvars_fluid_orig; i++) free(initvar_fluid_names_orig[i]);
  free(initvar_fluid_names_orig);
  for (int i = 0; i < numvars_emfield_file; i++) free(initvar_emfield_names_file[i]);
  free(initvar_emfield_names_file);

  return(EXIT_SUCCESS);
}



