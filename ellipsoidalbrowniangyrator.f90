!Langevin equations for an overdamped ellipsoid, acting as a Brownian gyrator.

!Developed by Soham Dutta (University of Calcutta). Last updated on 19.11.2025.

!This code computes the average angular velocity by the solving the corresponding dynamics.

!The data consists of the variation of average angular velocity with mobility difference.

!****************************************************************************************************

program browniangyrator

implicit none

double precision gasdev

double precision ran,ranr,ranx,rany,summ,mean,phi,x,y,t,dt

double precision pi,gr,kphi,k,phi0,Tx,Ty,Tr

double precision gpar,gper,gxx,gyy,gxy,deltagamma

double precision delx,dely,dr,omega,total,omegaavg

integer idum,i,n,m,trans

!************************************Simulation parameters*******************************************

pi=4.0d0*atan(1.0d0)

n=10000000 

trans=1000000 

dt=0.0010d0 

gr=1.0d0

Tr=1.0d0 

Tx=1.0d0

Ty=5.0d0 

k=1.0d0

kphi=50.0d0

phi0=0.780d0

open(1,file='tx1ty5.dat',status='new')

!************************************Mean of the Gaussian random numbers*****************************

summ=0.0d0

idum=986754329 

do i=1,n

ran=gasdev(idum)

summ=summ+ran

enddo

mean=summ/real(n)

!**************************Euler's scheme, PBC and Langevin dynamics (two-temp.)*********************

do m=0,100 

write(*,*) m 

gper=1.0d0 

gpar=gper+(0.10d0*m)

deltagamma=gpar-gper

phi=0.0d0

x=0.0d0

y=0.0d0

t=0.0d0

total=0.0d0

do i=1,n 

if(deltagamma.eq.0.0d0) then

phi=0.0d0

else

ranr=gasdev(idum)-mean

phi=phi-(dt*gr*kphi*(phi-phi0))+(ranr*sqrt(2.0d0*gr*Tr*dt)) 

if(phi.lt.(phi0-pi)) then

  phi=phi+(2.0d0*pi)

endif

if(phi.gt.(phi0+pi)) then

  phi=phi-(2.0d0*pi)

endif

endif

gxx=(gpar*cos(phi)*cos(phi))+(gper*sin(phi)*sin(phi))

gyy=(gper*cos(phi)*cos(phi))+(gpar*sin(phi)*sin(phi))

gxy=deltagamma*sin(phi)*cos(phi)

ranx=gasdev(idum)-mean 

rany=gasdev(idum)-mean 

delx=-dt*k*((gxx*x)+(gxy*y))+((sqrt(2*gpar*Tx*dt)*cos(phi)*ranx)-(sqrt(2*gper*Tx*dt)*sin(phi)*rany))    

x=x+delx

dely=-dt*k*((gyy*y)+(gxy*x))+((sqrt(2*gpar*Ty*dt)*sin(phi)*ranx)+(sqrt(2*gper*Ty*dt)*cos(phi)*rany))

y=y+dely

t=t+dt

dr=(x*dely-y*delx)/(x*x+y*y)

omega=dr/dt 

if(i.gt.trans) then 

 total=total+omega
  
endif

enddo 

omegaavg=total/real(n-trans)

write(1,*) deltagamma,omegaavg

enddo 

end program
 
!****************************************gasdev()subroutine******************************************

function gasdev(idum)
integer idum
double precision gasdev
integer iset
double precision fac,gset,rsq,v1,v2,ran1
save iset,gset
data iset/0/
if (iset.eq.0) then
1       v1=2.0d0*ran1(idum)-1.0d0
v2=2.0d0*ran1(idum)-1.0d0
rsq=v1**2+v2**2
if(rsq.ge.1..or.rsq.eq.0.)goto 1
fac=sqrt(-2.0d0*log(rsq)/rsq)
gset=v1*fac
gasdev=v2*fac
iset=1
else
gasdev=gset
iset=0
endif
return
end

function ran1(idum)
integer idum,ia,im,iq,ir,ntab,ndiv
double precision ran1,am,eps,rnmx
parameter (ia=16807,im=2147483647,am=1.0d0/im,IQ=127773,ir=2836)
parameter (ntab=32)
parameter (ndiv=1+(im-1)/ntab)
parameter (eps=1.2e-7)
parameter (rnmx=1.-eps)
integer j,k,iv(ntab),iy
save iv,iy
data iv /ntab*0/, iy /0/
if (idum.le.0.or.iy.eq.0) then
idum=max(-idum,1)
do 11 j=ntab+8,1,-1
k=idum/iq
idum=ia*(idum-k*iq)-ir*k
if (idum.lt.0) idum=idum+im
if (j.le.ntab) iv(j)=idum
11 continue
iy=iv(1)
endif
k=idum/iq
idum=ia*(idum-k*iq)-ir*k
if (idum.lt.0) idum=idum+im
j=1+iy/ndiv
iy=iv(j)
iv(j)=idum
ran1=min(am*iy,rnmx)
return
end
