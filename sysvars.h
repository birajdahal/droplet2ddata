/*=============================================================*/
int N,M;

double *u;
double *U0;

double *b;
double *v;

double **Jx;
double **Jy;
double **J1x;
double **J1y;

double *bx;
double *by;

double eps;

int *indx;
int *indy;
int BAD;
/*---------------------------*/

double Lx,Ly;
double dx,dy;

double tend;
double mass,mass0;
double Et;
double hbar;

/*-------------------------*/
double dt,tt;

double tnext;
double dtnext;
/*-------------------------*/
double xx,yy;
double tol;
