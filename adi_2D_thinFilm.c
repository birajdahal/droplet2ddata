/*=====================================*/
/* PDE simulation for a thin film equation driven by van-der-Waals disjoining pressure using ADI-Newton scheme

Model: equation (5.6) in Witelski & Bowen, ADI schemes for higher-order nonlinear diffusion equations, Applied Numerical Mathematics (2003) doi:10.1016/S0168-9274(02)00194-0

h_t + div (h^3 nabla(laplacian(h) - PP(u))) = 0
where
PP(u) = eps^2/h^3 - eps^3/h^4

0 < x < Lx, 0 < y < Ly
with Neumann / no-flux boundary conditions

initial condition: U0[i] = hbar + small sin/cos waves

Nondimensional_parameters:

eps = 0.1
hbar = 0.2

Adapted from Weifan Liu's code used for doi:10.1093/imamat/hxaa036
IMA Journal of Applied Mathematics (2020)

*/

/*COMPILE WITH 

cc adi_2D_thinFilm.c -lm -O3
*/

/* Visualization:

viz_2D_thinFilm.py

*/


/* 2025.09.16 */

#include<stdio.h>
#include<math.h>
#include<stdlib.h>
#include"myalloc.h"

/*--------------------------------------------------------*/
#define sqr(x) ((x)*(x))
#define cub(x) ((x)*(x)*(x))
#define max(a,b) ((a)>(b)? (a):(b))
#define sgn(x) ((x)>=0.0 ? 1.0 : -1.0)
#define pi M_PI
/*------------------------------------------------------------------------*/
/* swiped from numerical recipes (2nd) bandec.c, banbks.c */
#define swap(a,b) {double temp=(a);(a)=(b);(b)=temp;}
#define TINY 1.0e-20
#define max(a,b) ((a)>(b)? (a):(b))
#define min(a,b) ((b)>(a)? (a):(b))

#include "banded.h"
#include "banded.c"

#include "sysvars.h"

/*-------------------------*/
double Pi(double h,double x,double y);
double norm(double *u);
double Q(double h,double x,double y);
double energy(double *u);

int F1(double *u);
int timestep(double tt);
int run();
int memory_setup();

/*-------------------------*/
/*-------------------------*/

FILE *out;
FILE *outmass;
FILE *outic;

int main(int argc,char *argv[])
{
	#include"tempvars.h"

	int i,j;
	double f;
	double wid;
	double uu,zz;

    char text[100];
	
	eps=0.1; 
	
	hbar=.2; 

	/*-------------------------*/
	Lx=5.0; // 5.0, 10.0
	Ly=5.0; // 5.0, 10.0

	dt=1e-3;
	N=100;
	M=100;

	dx=Lx/(N-1);
	dy=Ly/(M-1);
	
	memory_setup();
	

	tol=1e-6;

	/*-------------------------*/
	out=fopen("film.dat","w");
	outmass=fopen("filmmass.dat","w");
	outic=fopen("filmic.dat","w");

	/*--------------------*/

	
	/*--------------------------*/
	/*******************************************************************/
	tt=0.0; /* set IC */
	
	for(j=0;j<M;++j)
	{
		for (i=0;i<N;++i)
		{
			yy=j*dy;
			xx=i*dx;
			
			        // U0[j*N+i]=hbar+.02*cos(xx*2*pi/Lx)*cos(yy*2*pi/Ly)+.01*cos(xx*4*pi/Lx)*cos(yy*4*pi/Ly); // symmetric
			        
 U0[j*N+i]=hbar+.02*cos(xx*2*pi/Lx)*cos(yy*2*pi/Ly)+.01*cos(xx*4*pi/Lx)*cos(yy*4*pi/Ly) + .02*cos(xx*2*pi/Lx)*cos(yy*4*pi/Ly) + .03*cos(xx*4*pi/Lx); // symmetric
			        
// U0[j*N+i] = hbar+.02*cos(xx*2*pi/Lx)*cos(yy*2*pi/Ly)+		      0.02*cos(6*pow((xx-0.3*Lx)*pi/Lx,2.0))*cos(6*pow((yy-0.2*Ly)*pi/Ly,2.0)); // asymmetric
			
			
		
		}
	}


	mass0=0;

	for(j=0;j<M-1;++j)
		for (i=0;i<N-1;++i)
        {                            mass0+=(U0[j*N+i]+U0[(j+1)*N+i]+U0[j*N+i+1]+U0[(j+1)*N+(i+1)])/4*dx*dy;
        }


	tnext=0;
	
	dtnext=1.0; //1.0, 5.0; time interval for saving data
	
	tend=200; // 200, 300

	run();
	
	// print IC
	for(j=0;j<M;++j)
	{
		for (i=0;i<N;++i)
		{
			yy=j*dy;
			xx=i*dx;
			fprintf(outic,"%g\t %g\t %g\t %g\n",xx,yy,u[j*N+i],tt);
		}
	}
	
	for(j=0;j<M;++j)
		for (i=0;i<N;++i)
	{
		yy=j*dy;
		xx=i*dx;

		fprintf(out,"%g\t %g\t %g\t %g\n",xx,yy,u[j*N+i],tt);

	}

	fflush(out);

	return(0);
}
/*******************************************************************/
/*******************************************************************/

int run()
{
	int i,j;
	int count;


	while(tt<tend)
	{
		count=0;

		for (i=0;i<N*M;++i)
		{
			b[i]=1.0;
			u[i]=U0[i];
		}

		while (norm(b)>tol)
		{
			timestep(tt);

			count+=1;

// 			printf("residual==%g\n",norm(b));

			if (count>20)
			{
				printf("Too many iterations\n");

				exit(1);

			}

		}

		tt+=dt;

		for (i=0;i<N*M;++i)
			U0[i]=u[i];
	


		if (tt>tnext)
		{
			
			
		
			for(j=0;j<M;++j)
				for (i=0;i<N;++i)
			{
				yy=j*dy;
				xx=i*dx;

				fprintf(out,"%g\t %g\t %g\t %g\n",xx,yy,u[j*N+i],tt);

			}

			fprintf(out,"\n\n");
			fflush(out);
			
			
			mass=0;

			for(j=0;j<M-1;++j)
				for (i=0;i<N-1;++i)
			{

				mass+=(u[j*N+i]+u[(j+1)*N+i]+u[j*N+i+1]+u[(j+1)*N+(i+1)])/4*dx*dy;
				Et=energy(u);

			}
			
			printf("tt=%g\t energy=%g\t mass=%g\n", tt, Et, mass);
			
			fprintf(outmass,"%g\t %.16g\t %.16g\t %.16g\n",tt,Et,mass-mass0,mass);
			fflush(outmass);

			tnext=tt+dtnext;
		}


	}
	
	return 0;
}




int timestep(double tt) /* return 1=good, 0=bad */
{
	int i,j,ni;
	double uxm,uxp,uym,uyp,u0;
	double uxmm,uxpp,uymm,uypp;
	double uxpyp,uxpym,uxmym,uxmyp;

    #include"tempvars.h"

    for(i=0;i<N;++i)
        for (j=0;j<5;++j)
           Jx[i][j]=0;

    for(i=0;i<M;++i)
        for (j=0;j<5;++j)
        Jy[i][j]=0;

    F1(u); // set up F1(u) for ADI-Newton

    // Lx w = -F1(u) step
    for (j=0;j<M;++j)
    {
        for (i=0;i<N;++i)
        {
            u0=u[j*N+i];
            
            if (i==0)/*left outer bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=uxp;

                uxmm=uxpp;

                if (j==M-1) /*upper left corner*/
                {
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uyp=uym;
                    uypp=uymm;

                    uxpym=u[(j-1)*N+i+1];
                    uxpyp=uxpym;

                }
                else if (j==0) /*lower left corner*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=uyp;
                    uymm=uypp;
                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=uxpyp;
            

                }
                else if (j==M-2) /*inner upper left*/
                {

                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];

                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];

                    uypp=u0;

                }
                else if (j==1) /*inner lower left*/
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];

                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];

                    uymm=u0;
            

                }
                else
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uypp=u[(j+2)*N+i];

                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];
            

                }


                uxmyp=uxpyp;
                uxmym=uxpym;



            }
            else if (i==N-1)/*right outer bdy*/
            {
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];
                uxp=uxm;

                uxpp=uxmm;
        

                if (j==M-1) /*upper right corner*/
                {

                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uyp=uym;
                    uypp=uymm;
                    uxmym=u[(j-1)*N+i-1];
                    uxmyp=uxmym;


                }
                else if (j==0) /*lower right corner*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=uyp;
                    uymm=uypp;

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=uxmyp;

                }
                else if (j==M-2) /*inner upper right*/
                {

                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uypp=u0;

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=u[(j-1)*N+i-1];

                }
                else if (j==1) /*inner lower right*/
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uymm=u0;

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=u[(j-1)*N+i-1];
                }
                else
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uypp=u[(j+2)*N+i];

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=u[(j-1)*N+i-1];

                }


                uxpyp=uxmyp;
                uxpym=uxmym;



            }
            else if (j==M-1 && i>0 && i<N-1) /*top outer bdy, excluding the corner pts*/
            {
                uym=u[(j-1)*N+i];
                uymm=u[(j-2)*N+i];
                uyp=uym;

                uypp=uymm;

                uxm=u[j*N+i-1];
                uxp=u[j*N+i+1];

                uxmym=u[(j-1)*N+i-1];
                uxpym=u[(j-1)*N+i+1];

                if (i==1) /*left*/
                {
                    uxpp=u[j*N+i+2];
                    uxmm=u0;
                }
                else if (i==N-2) /*right*/
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u0;
                }
                else
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u[j*N+i+2];
                }

                uxmyp=uxmym;
                uxpyp=uxpym;

            }
            else if (j==0 && i>0 && i<N-1)/*bottom outer bdy, excluding the corner pts*/
            {
                uyp=u[(j+1)*N+i];
                uypp=u[(j+2)*N+i];
                uym=uyp;

                uymm=uypp;

                uxmyp=u[(j+1)*N+i-1];
                uxpyp=u[(j+1)*N+i+1];

                uxm=u[j*N+i-1];
                uxp=u[j*N+i+1];
                uxmym=uxmyp;
                uxpym=uxpyp;

                if (i==1) /*left*/
                {
                    uxpp=u[j*N+i+2];
                    uxmm=u0;
                }
                else if (i==N-2) /*right*/
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u0;
                }
                else
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u[j*N+i+2];
                }
            }
            else if (i==1 && j>0 && j<M-1) /*inner left bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u0;

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];

                if (j==M-2) /*inner corner-upper left*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u0;
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }
                else if (j==1) /*inner corner - lower left*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u0;

                }
                else
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }



            }
            else if (i==N-2 && j>0 && j<M-1) /*inner right bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u0;
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];
        

                if (j==M-2) /*inner corner-upper right*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u0;
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }
                else if (j==1) /*inner corner - lower right*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u0;

                }
                else
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }

            }
            else if (j==M-2 && i>1 && i<N-2) /*inner top excluding the inner corner*/
            {
                uyp=u[(j+1)*N+i];
                uypp=u0;
                uym=u[(j-1)*N+i];
                uymm=u[(j-2)*N+i];

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];

                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];


            }
            else if (j==1 && i>1 && i<N-2)/*inner bottom excluding the bottom corner */
            {
                uyp=u[(j+1)*N+i];
                uypp=u[(j+2)*N+i];
                uym=u[(j-1)*N+i];
                uymm=u0;

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];

                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];

            }
            else
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];
                uym=u[(j-1)*N+i];
                uyp=u[(j+1)*N+i];
                uymm=u[(j-2)*N+i];
                uypp=u[(j+2)*N+i];

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmyp=u[(j+1)*N+i-1];
                uxmym=u[(j-1)*N+i-1];
    
            }
	
            t1 = dx*dx;
            t2 = t1*t1;
            t5 = u0+uxm;
            t9 = t5*t5*t5/t2*dt/8.0;
            
            
            
            Jx[i][0]=t9;
            
            t1 = 1/dx;
            t3 = u0+uxp;
            t7 = dx*dx;
            t11 = u0+uxm;
            t12 = t11*t11/4.0;
            t14 = eps*eps;
            t15 = u0*u0;
            t23 = 2.0*u0;
            t25 = 1/t7;
            t28 = dy*dy;
            t29 = 1/t28;
            t31 = uxm*uxm;
            t37 = 1.0-eps/uxm;
            t39 = 2.0*uxm;
            t51 = t31*t31;
            t64 = (-1/dx/t7*t3*t3*t3/8.0-3.0/2.0*(-(1.0-eps/u0)/u0/t15*t14+t25*(uxp-
            t23+uxm)+t29*(uyp-t23+uym)+t37/uxm/t31*t14-t25*(u0-t39+uxmm)-t29*(uxmyp-t39+
            uxmym))*t1*t12-(3.0*t25-3.0*t37/t51*t14+1/uxm/t51*eps*t14+2.0*t29)*t1*t11*t12/
            2.0)*t1*dt;
            
            
            Jx[i][1]=t64;
            
            t1 = 1/dx;
            t3 = u0+uxp;
            t4 = t3*t3/4.0;
            t6 = eps*eps;
            t7 = uxp*uxp;
            t15 = 2.0*uxp;
            t17 = dx*dx;
            t18 = 1/t17;
            t21 = dy*dy;
            t22 = 1/t21;
            t24 = u0*u0;
            t30 = 1.0-eps/u0;
            t31 = t30/u0/t24*t6;
            t32 = 2.0*u0;
            t34 = t18*(uxp-t32+uxm);
            t36 = t22*(uyp-t32+uym);
            t44 = t24*t24;
            t54 = 3.0*t18-3.0*t30/t44*t6+1/u0/t44*eps*t6+2.0*t22;
            t56 = u0+uxm;
            t57 = t56*t56/4.0;
            t59 = uxm*uxm;
            t67 = 2.0*uxm;
            t81 = 1.0+(3.0/2.0*(-(1.0-eps/uxp)/uxp/t7*t6+t18*(uxpp-t15+u0)+t22*(uxpyp
            -t15+uxpym)+t31-t34-t36)*t1*t4+t54*t1*t3*t4/2.0-3.0/2.0*(-t31+t34+t36+(1.0-eps/
            uxm)/uxm/t59*t6-t18*(u0-t67+uxmm)-t22*(uxmyp-t67+uxmym))*t1*t57+t54*t1*t56*t57/
            2.0)*t1*dt;
            
            Jx[i][2]=t81;
            
            t1 = 1/dx;
            t3 = u0+uxp;
            t4 = t3*t3/4.0;
            t6 = eps*eps;
            t7 = uxp*uxp;
            t13 = 1.0-eps/uxp;
            t15 = 2.0*uxp;
            t17 = dx*dx;
            t18 = 1/t17;
            t21 = dy*dy;
            t22 = 1/t21;
            t24 = u0*u0;
            t32 = 2.0*u0;
            t43 = t7*t7;
            t56 = u0+uxm;
            t64 = (3.0/2.0*(-t13/uxp/t7*t6+t18*(uxpp-t15+u0)+t22*(uxpyp-t15+uxpym)+(
            1.0-eps/u0)/u0/t24*t6-t18*(uxp-t32+uxm)-t22*(uyp-t32+uym))*t1*t4+(3.0*t13/t43*
            t6-1/uxp/t43*eps*t6-3.0*t18-2.0*t22)*t1*t3*t4/2.0-1/dx/t17*t56*t56*t56/8.0)*t1*
            dt;
            
            
            Jx[i][3]=t64;
            
            t1 = dx*dx;
            t2 = t1*t1;
            t5 = u0+uxp;
            t9 = t5*t5*t5/t2*dt/8.0;
            
            
            Jx[i][4]=t9;

			}



			Jx[0][3]+=Jx[0][1];
			Jx[0][4]+=Jx[0][0];

			Jx[1][2]+=Jx[1][0];

			Jx[N-1][1]+=Jx[N-1][3];
			Jx[N-1][0]+=Jx[N-1][4];

			Jx[N-2][2]+=Jx[N-2][4];

			for (i=0;i<N;++i)
			    bx[i]=b[j*N+i];

			band2lu(Jx,N,2,2,J1x,indx);
			bandsolve(Jx,N,2,2,J1x,indx,bx);

			/*Update b to be the solution*/
			for (i=0;i<N;++i)
			    b[j*N+i]=bx[i];


		}

    // Ly v = w step
    for (i=0;i<N;++i)
    {

        for (j=0;j<M;++j)
        {
            u0=u[j*N+i];
            
        /* stuff for 13-pt stencil */

            if (i==0)/*left outer bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=uxp;

                uxmm=uxpp;
        
                if (j==M-1) /*upper left corner*/
                {
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uyp=uym;
                    uypp=uymm;

                    uxpym=u[(j-1)*N+i+1];
                    uxpyp=uxpym;

                }
                else if (j==0) /*lower left corner*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=uyp;
                    uymm=uypp;
                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=uxpyp;
            
                }
                else if (j==M-2) /*inner upper left*/
                {

                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];

                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];

                    uypp=u0;
            

                }
                else if (j==1) /*inner lower left*/
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];

                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];

                    uymm=u0;
            

                }
                else
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uypp=u[(j+2)*N+i];

                    uxpyp=u[(j+1)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];

                }


                uxmyp=uxpyp;
                uxmym=uxpym;



            }
            else if (i==N-1)/*right outer bdy*/
            {
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];
                uxp=uxm;

                uxpp=uxmm;
        

                if (j==M-1) /*upper right corner*/
                {

                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uyp=uym;
                    uypp=uymm;
                    uxmym=u[(j-1)*N+i-1];
                    uxmyp=uxmym;
            
                }
                else if (j==0) /*lower right corner*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=uyp;
                    uymm=uypp;

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=uxmyp;
        

                }
                else if (j==M-2) /*inner upper right*/
                {

                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uypp=u0;

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=u[(j-1)*N+i-1];



                }
                else if (j==1) /*inner lower right*/
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uymm=u0;

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=u[(j-1)*N+i-1];
            
                }
                else
                {
                    uym=u[(j-1)*N+i];
                    uyp=u[(j+1)*N+i];
                    uymm=u[(j-2)*N+i];
                    uypp=u[(j+2)*N+i];

                    uxmyp=u[(j+1)*N+i-1];
                    uxmym=u[(j-1)*N+i-1];
            
                }


                uxpyp=uxmyp;
                uxpym=uxmym;



            }
            else if (j==M-1 && i>0 && i<N-1) /*top outer bdy, excluding the corner pts*/
            {
                uym=u[(j-1)*N+i];
                uymm=u[(j-2)*N+i];
                uyp=uym;

                uypp=uymm;

                uxm=u[j*N+i-1];
                uxp=u[j*N+i+1];

                uxmym=u[(j-1)*N+i-1];
                uxpym=u[(j-1)*N+i+1];

                if (i==1) /*left*/
                {
                    uxpp=u[j*N+i+2];
                    uxmm=u0;
                }
                else if (i==N-2) /*right*/
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u0;
                }
                else
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u[j*N+i+2];
                }

                uxmyp=uxmym;
                uxpyp=uxpym;

            }
            else if (j==0 && i>0 && i<N-1)/*bottom outer bdy, excluding the corner pts*/
            {
                uyp=u[(j+1)*N+i];
                uypp=u[(j+2)*N+i];
                uym=uyp;

                uymm=uypp;

                uxmyp=u[(j+1)*N+i-1];
                uxpyp=u[(j+1)*N+i+1];

                uxm=u[j*N+i-1];
                uxp=u[j*N+i+1];
                uxmym=uxmyp;
                uxpym=uxpyp;
        

                if (i==1) /*left*/
                {
                    uxpp=u[j*N+i+2];
                    uxmm=u0;
                }
                else if (i==N-2) /*right*/
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u0;
                }
                else
                {
                    uxmm=u[j*N+i-2];
                    uxpp=u[j*N+i+2];
                }
            }
            else if (i==1 && j>0 && j<M-1) /*inner left bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u0;

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];


                if (j==M-2) /*inner corner-upper left*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u0;
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }
                else if (j==1) /*inner corner - lower left*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u0;

                }
                else
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }



            }
            else if (i==N-2 && j>0 && j<M-1) /*inner right bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u0;
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];
        
                if (j==M-2) /*inner corner-upper right*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u0;
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }
                else if (j==1) /*inner corner - lower right*/
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u0;

                }
                else
                {
                    uyp=u[(j+1)*N+i];
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uymm=u[(j-2)*N+i];

                }

            }
            else if (j==M-2 && i>1 && i<N-2) /*inner top excluding the inner corner*/
            {
                uyp=u[(j+1)*N+i];
                uypp=u0;
                uym=u[(j-1)*N+i];
                uymm=u[(j-2)*N+i];

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];

                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];
    

            }
            else if (j==1 && i>1 && i<N-2)/*inner bottom excluding the bottom corner */
            {
                uyp=u[(j+1)*N+i];
                uypp=u[(j+2)*N+i];
                uym=u[(j-1)*N+i];
                uymm=u0;

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmym=u[(j-1)*N+i-1];
                uxmyp=u[(j+1)*N+i-1];

                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];


            }
            else
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uxmm=u[j*N+i-2];
                uym=u[(j-1)*N+i];
                uyp=u[(j+1)*N+i];
                uymm=u[(j-2)*N+i];
                uypp=u[(j+2)*N+i];

                uxpyp=u[(j+1)*N+i+1];
                uxpym=u[(j-1)*N+i+1];
                uxmyp=u[(j+1)*N+i-1];
                uxmym=u[(j-1)*N+i-1];

            }

        t1 = dy*dy;
        t2 = t1*t1;
        t5 = u0+uym;
        t9 = t5*t5*t5/t2*dt/8.0;
        
        Jy[j][0]=t9;
        
        
        t1 = 1/dy;
        t3 = u0+uyp;
        t7 = dy*dy;
        t11 = u0+uym;
        t12 = t11*t11/4.0;
        t14 = eps*eps;
        t15 = u0*u0;
        t23 = 2.0*u0;
        t25 = dx*dx;
        t26 = 1/t25;
        t29 = 1/t7;
        t31 = uym*uym;
        t37 = 1.0-eps/uym;
        t39 = 2.0*uym;
        t51 = t31*t31;
        t64 = (-1/dy/t7*t3*t3*t3/8.0-3.0/2.0*(-(1.0-eps/u0)/u0/t15*t14+t26*(uxp-
        t23+uxm)+t29*(uyp-t23+uym)+t37/uym/t31*t14-t26*(uxpym-t39+uxmym)-t29*(u0-t39+
        uymm))*t1*t12-(3.0*t29-3.0*t37/t51*t14+1/uym/t51*eps*t14+2.0*t26)*t1*t11*t12/
        2.0)*t1*dt;
        
        Jy[j][1]=t64;
        
        t1 = 1/dy;
        t3 = u0+uyp;
        t4 = t3*t3/4.0;
        t6 = eps*eps;
        t7 = uyp*uyp;
        t15 = 2.0*uyp;
        t17 = dx*dx;
        t18 = 1/t17;
        t21 = dy*dy;
        t22 = 1/t21;
        t24 = u0*u0;
        t30 = 1.0-eps/u0;
        t31 = t30/u0/t24*t6;
        t32 = 2.0*u0;
        t34 = t18*(uxp-t32+uxm);
        t36 = t22*(uyp-t32+uym);
        t44 = t24*t24;
        t54 = 3.0*t22-3.0*t30/t44*t6+1/u0/t44*eps*t6+2.0*t18;
        t56 = u0+uym;
        t57 = t56*t56/4.0;
        t59 = uym*uym;
        t67 = 2.0*uym;
        t81 = 1.0+(3.0/2.0*(-(1.0-eps/uyp)/uyp/t7*t6+t18*(uxpyp-t15+uxmyp)+t22*(
        uypp-t15+u0)+t31-t34-t36)*t1*t4+t54*t1*t3*t4/2.0-3.0/2.0*(-t31+t34+t36+(1.0-eps
        /uym)/uym/t59*t6-t18*(uxpym-t67+uxmym)-t22*(u0-t67+uymm))*t1*t57+t54*t1*t56*t57
        /2.0)*t1*dt;
        
        
        Jy[j][2]=t81;
        
        t1 = 1/dy;
        t3 = u0+uyp;
        t4 = t3*t3/4.0;
        t6 = eps*eps;
        t7 = uyp*uyp;
        t13 = 1.0-eps/uyp;
        t15 = 2.0*uyp;
        t17 = dx*dx;
        t18 = 1/t17;
        t21 = dy*dy;
        t22 = 1/t21;
        t24 = u0*u0;
        t32 = 2.0*u0;
        t43 = t7*t7;
        t56 = u0+uym;
        t64 = (3.0/2.0*(-t13/uyp/t7*t6+t18*(uxpyp-t15+uxmyp)+t22*(uypp-t15+u0)+(
        1.0-eps/u0)/u0/t24*t6-t18*(uxp-t32+uxm)-t22*(uyp-t32+uym))*t1*t4+(3.0*t13/t43*
        t6-1/uyp/t43*eps*t6-2.0*t18-3.0*t22)*t1*t3*t4/2.0-1/dy/t21*t56*t56*t56/8.0)*t1*
        dt;
        
        Jy[j][3]=t64;
        
        t1 = dy*dy;
        t2 = t1*t1;
        t5 = u0+uyp;
        t9 = t5*t5*t5/t2*dt/8.0;
        
        
        Jy[j][4]=t9;

    }



        Jy[0][3]+=Jy[0][1];
        Jy[0][4]+=Jy[0][0];

        Jy[1][2]+=Jy[1][0];

        Jy[M-1][1]+=Jy[M-1][3];
        Jy[M-1][0]+=Jy[M-1][4];

        Jy[M-2][2]+=Jy[M-2][4];


        for (j=0;j<M;++j)
            by[j]=b[j*N+i];

        band2lu(Jy,M,2,2,J1y,indy);
        bandsolve(Jy,M,2,2,J1y,indy,by);


        /*Update b to be the solution*/
        for (j=0;j<M;++j)
            b[j*N+i]=by[j];


 }

    // u + v -> u step
    for(i=0;i<N*M;++i)
        u[i]+=b[i];

    return(0);
}

// F1(u)
int F1(double *u)
{
	int i,j;
	double uxm,uxp,uym,uyp,u0;
	double uxmm,uxpp,uymm,uypp;
	double uxpyp,uxpym,uxmym,uxmyp;
	double u0old;
	
    #include"tempvars.h"

	for (i=0;i<N*M;++i)
		b[i]=0;

	for (j=0;j<M;++j)
		for (i=0;i<N;++i)
	{
		u0=u[j*N+i];
	
		if (i==0)/*left outer bdy*/
		{
			uxp=u[j*N+i+1];
			uxpp=u[j*N+i+2];
			uxm=uxp;

			uxmm=uxpp;

			
			if (j==M-1) /*upper left corner*/
			{
				uym=u[(j-1)*N+i];
				uymm=u[(j-2)*N+i];
				uyp=uym;
				uypp=uymm;

				uxpym=u[(j-1)*N+i+1];
				uxpyp=uxpym;

			}
			else if (j==0) /*lower left corner*/
			{
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uym=uyp;
				uymm=uypp;
				uxpyp=u[(j+1)*N+i+1];
				uxpym=uxpyp;
				
			}
			else if (j==M-2) /*inner upper left*/
			{

				uym=u[(j-1)*N+i];
				uyp=u[(j+1)*N+i];
				uymm=u[(j-2)*N+i];

				uxpyp=u[(j+1)*N+i+1];
				uxpym=u[(j-1)*N+i+1];

				uypp=u0;
				

			}
			else if (j==1) /*inner lower left*/
			{
				uym=u[(j-1)*N+i];
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];

				uxpyp=u[(j+1)*N+i+1];
				uxpym=u[(j-1)*N+i+1];

				uymm=u0;

			}
			else
			{
				uym=u[(j-1)*N+i];
				uyp=u[(j+1)*N+i];
				uymm=u[(j-2)*N+i];
				uypp=u[(j+2)*N+i];

				uxpyp=u[(j+1)*N+i+1];
				uxpym=u[(j-1)*N+i+1];
				
			}


			uxmyp=uxpyp;
			uxmym=uxpym;



		}
		else if (i==N-1)/*right outer bdy*/
		{
			uxm=u[j*N+i-1];
			uxmm=u[j*N+i-2];
			uxp=uxm;

			uxpp=uxmm;
			

			if (j==M-1) /*upper right corner*/
			{

				uym=u[(j-1)*N+i];
				uymm=u[(j-2)*N+i];
				uyp=uym;
				uypp=uymm;
				uxmym=u[(j-1)*N+i-1];
				uxmyp=uxmym;
				

			}
			else if (j==0) /*lower right corner*/
			{
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uym=uyp;
				uymm=uypp;

				uxmyp=u[(j+1)*N+i-1];
				uxmym=uxmyp;
				

			}
			else if (j==M-2) /*inner upper right*/
			{

				uym=u[(j-1)*N+i];
				uyp=u[(j+1)*N+i];
				uymm=u[(j-2)*N+i];
				uypp=u0;

				uxmyp=u[(j+1)*N+i-1];
				uxmym=u[(j-1)*N+i-1];
				
			}
			else if (j==1) /*inner lower right*/
			{
				uym=u[(j-1)*N+i];
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uymm=u0;

				uxmyp=u[(j+1)*N+i-1];
				uxmym=u[(j-1)*N+i-1];
				

			}
			else
			{
				uym=u[(j-1)*N+i];
				uyp=u[(j+1)*N+i];
				uymm=u[(j-2)*N+i];
				uypp=u[(j+2)*N+i];

				uxmyp=u[(j+1)*N+i-1];
				uxmym=u[(j-1)*N+i-1];
				

			}


			uxpyp=uxmyp;
			uxpym=uxmym;



		}
		else if (j==M-1 && i>0 && i<N-1) /*top outer bdy, excluding the corner pts*/
		{
			uym=u[(j-1)*N+i];
			uymm=u[(j-2)*N+i];
			uyp=uym;

			uypp=uymm;

			uxm=u[j*N+i-1];
			uxp=u[j*N+i+1];

			uxmym=u[(j-1)*N+i-1];
			uxpym=u[(j-1)*N+i+1];
			

			if (i==1) /*left*/
			{
				uxpp=u[j*N+i+2];
				uxmm=u0;
			}
			else if (i==N-2) /*right*/
			{
				uxmm=u[j*N+i-2];
				uxpp=u0;
			}
			else
			{
				uxmm=u[j*N+i-2];
				uxpp=u[j*N+i+2];
			}

			uxmyp=uxmym;
			uxpyp=uxpym;

		}
		else if (j==0 && i>0 && i<N-1)/*bottom outer bdy, excluding the corner pts*/
		{
			uyp=u[(j+1)*N+i];
			uypp=u[(j+2)*N+i];
			uym=uyp;

			uymm=uypp;

			uxmyp=u[(j+1)*N+i-1];
			uxpyp=u[(j+1)*N+i+1];

			uxm=u[j*N+i-1];
			uxp=u[j*N+i+1];
			uxmym=uxmyp;
			uxpym=uxpyp;
			

			if (i==1) /*left*/
			{
				uxpp=u[j*N+i+2];
				uxmm=u0;
			}
			else if (i==N-2) /*right*/
			{
				uxmm=u[j*N+i-2];
				uxpp=u0;
			}
			else
			{
				uxmm=u[j*N+i-2];
				uxpp=u[j*N+i+2];
			}
		}
		else if (i==1 && j>0 && j<M-1) /*inner left bdy*/
		{
			uxp=u[j*N+i+1];
			uxpp=u[j*N+i+2];
			uxm=u[j*N+i-1];
			uxmm=u0;

			uxpyp=u[(j+1)*N+i+1];
			uxpym=u[(j-1)*N+i+1];
			uxmym=u[(j-1)*N+i-1];
			uxmyp=u[(j+1)*N+i-1];
			

			if (j==M-2) /*inner corner-upper left*/
			{
				uyp=u[(j+1)*N+i];
				uypp=u0;
				uym=u[(j-1)*N+i];
				uymm=u[(j-2)*N+i];

			}
			else if (j==1) /*inner corner - lower left*/
			{
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uym=u[(j-1)*N+i];
				uymm=u0;

			}
			else
			{
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uym=u[(j-1)*N+i];
				uymm=u[(j-2)*N+i];

			}



		}
		else if (i==N-2 && j>0 && j<M-1) /*inner right bdy*/
		{
			uxp=u[j*N+i+1];
			uxpp=u0;
			uxm=u[j*N+i-1];
			uxmm=u[j*N+i-2];

			uxpyp=u[(j+1)*N+i+1];
			uxpym=u[(j-1)*N+i+1];
			uxmym=u[(j-1)*N+i-1];
			uxmyp=u[(j+1)*N+i-1];
			
			if (j==M-2) /*inner corner-upper right*/
			{
				uyp=u[(j+1)*N+i];
				uypp=u0;
				uym=u[(j-1)*N+i];
				uymm=u[(j-2)*N+i];

			}
			else if (j==1) /*inner corner - lower right*/
			{
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uym=u[(j-1)*N+i];
				uymm=u0;

			}
			else
			{
				uyp=u[(j+1)*N+i];
				uypp=u[(j+2)*N+i];
				uym=u[(j-1)*N+i];
				uymm=u[(j-2)*N+i];

			}

		}
		else if (j==M-2 && i>1 && i<N-2) /*inner top excluding the inner corner*/
		{
			uyp=u[(j+1)*N+i];
			uypp=u0;
			uym=u[(j-1)*N+i];
			uymm=u[(j-2)*N+i];

			uxpyp=u[(j+1)*N+i+1];
			uxpym=u[(j-1)*N+i+1];
			uxmym=u[(j-1)*N+i-1];
			uxmyp=u[(j+1)*N+i-1];

			uxp=u[j*N+i+1];
			uxpp=u[j*N+i+2];
			uxm=u[j*N+i-1];
			uxmm=u[j*N+i-2];
			

		}
		else if (j==1 && i>1 && i<N-2)/*inner bottom excluding the bottom corner */
		{
			uyp=u[(j+1)*N+i];
			uypp=u[(j+2)*N+i];
			uym=u[(j-1)*N+i];
			uymm=u0;

			uxpyp=u[(j+1)*N+i+1];
			uxpym=u[(j-1)*N+i+1];
			uxmym=u[(j-1)*N+i-1];
			uxmyp=u[(j+1)*N+i-1];

			uxp=u[j*N+i+1];
			uxpp=u[j*N+i+2];
			uxm=u[j*N+i-1];
			uxmm=u[j*N+i-2];
			
		}
		else
		{
			uxp=u[j*N+i+1];
			uxpp=u[j*N+i+2];
			uxm=u[j*N+i-1];
			uxmm=u[j*N+i-2];
			uym=u[(j-1)*N+i];
			uyp=u[(j+1)*N+i];
			uymm=u[(j-2)*N+i];
			uypp=u[(j+2)*N+i];

			uxpyp=u[(j+1)*N+i+1];
			uxpym=u[(j-1)*N+i+1];
			uxmyp=u[(j+1)*N+i-1];
			uxmym=u[(j-1)*N+i-1];
			
		}



      t1 = 1/dx;
      t2 = u0+uxp;
      t7 = eps*eps;
      t8 = uxp*uxp;
      t16 = 2.0*uxp;
      t18 = dx*dx;
      t19 = 1/t18;
      t22 = dy*dy;
      t23 = 1/t22;
      t25 = u0*u0;
      t32 = (1.0-eps/u0)/u0/t25*t7;
      t33 = 2.0*u0;
      t35 = t19*(uxp-t33+uxm);
      t37 = t23*(uyp-t33+uym);
      t40 = u0+uxm;
      t45 = uxm*uxm;
      t53 = 2.0*uxm;
      t62 = 1/dy;
      t63 = u0+uyp;
      t68 = uyp*uyp;
      t76 = 2.0*uyp;
      t83 = u0+uym;
      t88 = uym*uym;
      t96 = 2.0*uym;
      t105 = ((-(1.0-eps/uxp)/uxp/t8*t7+t19*(uxpp-t16+u0)+t23*(uxpyp-t16+uxpym)
+t32-t35-t37)*t1*t2*t2*t2/8.0-(-t32+t35+t37+(1.0-eps/uxm)/uxm/t45*t7-t19*(u0-
t53+uxmm)-t23*(uxmyp-t53+uxmym))*t1*t40*t40*t40/8.0)*t1+((-(1.0-eps/uyp)/uyp/
t68*t7+t19*(uxpyp-t76+uxmyp)+t23*(uypp-t76+u0)+t32-t35-t37)*t62*t63*t63*t63/8.0
-(-t32+t35+t37+(1.0-eps/uym)/uym/t88*t7-t19*(uxpym-t96+uxmym)-t23*(u0-t96+uymm)
)*t62*t83*t83*t83/8.0)*t62;


		u0old=U0[j*N+i];

		t107 = u0-u0old+dt*t105;



		b[j*N+i]=t107;
		b[j*N+i]*=(-1);



	}


    return 0;
}


double Pi(double h,double x,double y) /* disjoining pressure */
{
	double eh=eps/h;
	return(eh*eh*eh/eps*(1.0-eh));
}

double Q(double h,double x,double y)
{
	return (-sqr(eps)/2*1.0/sqr(h)+cub(eps)/3*1.0/cub(h));
}

double norm(double *u)
{
	double y;
	int i,j;
	y=0;

    for(j=0;j<M-1;++j)
        for (i=0;i<N-1;++i)
        {
            y+=(u[j*N+i]+u[(j+1)*N+i]+u[j*N+i+1]+u[(j+1)*N+(i+1)])/4*dx*dy;
        }


	return y;

}


double energy(double *u)
{
    double y,AA,BB;
    double u0,uxm,uxp,uxpp;
    double uym,uyp,uypp,uxpyp;
    double uxmyp,uxppyp,uxpypp,uxpym;
    double xx,yy;
    int i,j;
    y=0;

    for (j=0;j<M-1;++j)
        for (i=0;i<N-1;++i)
        {
            u0=u[j*N+i];
            
            yy=j*dy;
            xx=i*dx;
        
    
            if (i==0)/*left bdy*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=uxp;
                uyp=u[(j+1)*N+i];
    
                uxpyp=u[(j+1)*N+i+1];
                uxmyp=uxpyp;
                uxppyp=u[(j+1)*N+i+2];
    
    
                if (j==0)
                {
                    uypp=u[(j+2)*N+i];
                    uym=uyp;
                    uxpypp=u[(j+2)*N+i+1];
                    uxpym=uxpyp;
                }
                else if (j==M-2)
                {
                    uypp=u0;
                    uym=u[(j-1)*N+i];
                    uxpypp=uxp;
                    uxpym=u[(j-1)*N+i+1];
                }
                else
                {
                    uypp=u[(j+2)*N+i];
                    uym=u[(j-1)*N+i];
                    uxpypp=u[(j+2)*N+i+1];
                    uxpym=u[(j-1)*N+i+1];
                }
    
            }
            else if (i==N-2) /*right bdy*/
            {
                uxm=u[j*N+i-1];
                uxmyp=u[(j+1)*N+i-1];
                uxp=u[j*N+i+1];
                uxpyp=u[(j+1)*N+i+1];
                uxpp=u0;
                uxppyp=uyp;
                uyp=u[(j+1)*N+i];
    
                if (j==0)
                {
                    uym=uyp;
                    uxpym=uxpyp;
                    uxpypp=u[(j+2)*N+i+1];
                    uypp=u[(j+2)*N+i];
                }
                else if (j==M-2)
                {
                    uym=u[(j-1)*N+i];
                    uxpym=u[(j-1)*N+i+1];
                    uxpypp=uxp;
                    uypp=u0;
                }
                else
                {
                    uym=u[(j-1)*N+i];
                    uxpym=u[(j-1)*N+i+1];
                    uxpypp=u[(j+2)*N+i+1];
                    uypp=u[(j+2)*N+i];
                }
    
            }
            else if (j==0 && i>0 && i<N-2) /*bottom excluding the corner*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uyp=u[(j+1)*N+i];
                uxmyp=u[(j+1)*N+i-1];
                uxpyp=u[(j+1)*N+i+1];
                uxppyp=u[(j+1)*N+i+2];
                uypp=u[(j+2)*N+i];
                uxpypp=u[(j+2)*N+i+1];
                uym=uyp;
                uxpym=uxpyp;
            }
            else if (j==M-2 && i>0 && i<N-2) /*top excluding the corner*/
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uyp=u[(j+1)*N+i];
                uxmyp=u[(j+1)*N+i-1];
                uxpyp=u[(j+1)*N+i+1];
                uxppyp=u[(j+1)*N+i+2];
                uypp=u0;
                uxpypp=uxp;
                uym=u[(j-1)*N+i];
                uxpym=u[(j-1)*N+i+1];
            }
            else
            {
                uxp=u[j*N+i+1];
                uxpp=u[j*N+i+2];
                uxm=u[j*N+i-1];
                uyp=u[(j+1)*N+i];
                uxmyp=u[(j+1)*N+i-1];
                uxpyp=u[(j+1)*N+i+1];
                uxppyp=u[(j+1)*N+i+2];
                uypp=u[(j+2)*N+i];
                uxpypp=u[(j+2)*N+i+1];
                uym=u[(j-1)*N+i];
                uxpym=u[(j-1)*N+i+1];
            }

                        AA=sqr((uxp-uxm)/dx*.5)+sqr((uyp-uym)/dy*.5)+sqr((uxpyp-uxmyp)/dx*.5)+sqr((uypp-u0)/dy*.5);
                        BB=sqr((uxppyp-uyp)/dx*.5)+sqr((uxpypp-uxp)/dy*.5)+sqr((uxpp-u0)/dx*.5)+sqr((uxpyp-uxpym)/dy*.5);
                        y+=((AA+BB)*.5+(Q(u0,xx,yy)+Q(uxp,xx+dx,yy)+Q(uyp,xx,yy+dy)+Q(uxpyp,xx+dx,yy+dy)))*.25*dx*dy;

	}



    return y;
}


/*------------------------------------------------------*/

int memory_setup()
{
	/*--------------------*/
    /*-------------------------------(Dynamic Memory allocation stuff)------*/

	u=myalloc(N*M);
	v=myalloc(N*M);
	U0=myalloc(N*M);

	b=myalloc(N*M);

	bx=myalloc(N);
	by=myalloc(M);

	Jx=matrix(N,5);
	Jy=matrix(M,5);
    J1x=matrix(N,5);
	J1y=matrix(M,5);

	indx=myalloci(N);
	indy=myalloci(M);
	
	return(0);

}
/*------------------------------------------------------*/
