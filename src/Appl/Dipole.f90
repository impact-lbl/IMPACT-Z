!----------------------------------------------------------------
! (c) Copyright, 2019 by the Regents of the University of California.
! Dipoleclass: Dipole beam line element class
!             in Lattice module of APPLICATION layer.
! Version: 2.1
! Author: Ji Qiang, LBNL
! Descriion: This class defines the linear transfer map and field
!              for the Dipole beam line elment.
! Comments:
!----------------------------------------------------------------
      module Dipoleclass
        use PhysConstclass
        use Dataclass
        integer, private, parameter :: Nparam = 15
        type Dipole
          !Itype = 4
          integer :: Nseg,Mapstp,Itype
          double precision :: Length
          double precision, dimension(Nparam) :: Param
          ! Param(1) : zedge
          !      (2) : x field strength
          !      (3) : y field strength
          !      (4) : file ID: < 100, using t integration; > 100 but < 200 using z map + csr wake;
          !            >200 using z map + space-charge 
          !      (5) : radius
          !      (11) : x misalignment error
          !      (12) : y misalignment error
          !      (13) : rotation error x
          !      (14) : rotation error y
          !      (15) : rotation error z
        end type Dipole
        interface getparam_Dipole
          module procedure getparam1_Dipole,  &
                          getparam2_Dipole,   &
                          getparam3_Dipole
        end interface
        interface setparam_Dipole
          module procedure setparam1_Dipole,  &
                          setparam2_Dipole, setparam3_Dipole
        end interface
      contains
        subroutine construct_Dipole(this,numseg,nmpstp,type,blength)
        implicit none
        type (Dipole), intent(out) :: this
        integer, intent(in) :: numseg,nmpstp,type
        double precision, intent(in) :: blength
        
        this%Nseg = numseg
        this%Mapstp = nmpstp
        this%Itype = type
        this%Length = blength

        this%Param = 0.0

        end subroutine construct_Dipole
   
        subroutine setparam1_Dipole(this,i,value)
        implicit none
        type (Dipole), intent(inout) :: this
        integer, intent(in) :: i
        double precision, intent(in) :: value

        this%Param(i) = value

        end subroutine setparam1_Dipole

        subroutine setparam2_Dipole(this,values)
        implicit none
        type (Dipole), intent(inout) :: this
        double precision, dimension(:), intent(in) :: values

        this%Param(1:Nparam) = values(1:Nparam)

        end subroutine setparam2_Dipole

        subroutine setparam3_Dipole(this,numseg,nmpstp,type,blength)
        implicit none
        type (Dipole), intent(inout) :: this
        integer, intent(in) :: numseg,nmpstp,type
        double precision, intent(in) :: blength
        
        this%Nseg = numseg
        this%Mapstp = nmpstp
        this%Itype = type
        this%Length = blength

        end subroutine setparam3_Dipole
   
        subroutine getparam1_Dipole(this,i,blparam) 
        implicit none 
        type (Dipole), intent(in) :: this
        integer, intent(in) :: i
        double precision, intent(out) :: blparam

        blparam = this%Param(i)

        end subroutine getparam1_Dipole
  
        subroutine getparam2_Dipole(this,blparams)
        implicit none
        type (Dipole), intent(in) :: this
        double precision, dimension(:), intent(out) :: blparams

        blparams(1:Nparam) = this%Param(1:Nparam)

        end subroutine getparam2_Dipole

        subroutine getparam3_Dipole(this,blength,bnseg,bmapstp,&
                                       btype)
        implicit none
        type (Dipole), intent(in) :: this
        double precision, intent(out) :: blength
        integer, intent(out) :: bnseg,bmapstp,btype

        blength = this%Length
        bnseg = this%Nseg
        bmapstp = this%Mapstp
        btype = this%Itype

        end subroutine getparam3_Dipole
       
!------------------------------------------------------------------------
!The linear map calculation for the dipole is not correct
        subroutine maplinear_Dipole(t,tau,xm,this,refpt,Bchg,Bmass)
        implicit none
        include 'mpif.h'
        double precision, intent(in) :: t,tau,Bchg,Bmass
        double precision, dimension(6,6), intent(out) :: xm
        double precision, dimension(6), intent(inout) :: refpt
        type (Dipole), intent(in) :: this
        double precision, dimension(18) :: y
        double precision :: h,t0,gi,betai,ui,squi,sqi3
        double precision :: dlti,thli,gf,betaf,uf,squf,sqf3
        double precision :: dltf,thlf,zedge,escale,tfin
        integer  :: mpstp

        xm = 0.0

        zedge = this%Param(1)
        escale = this%Param(2)
        mpstp = this%Mapstp

        y(1)=0.0
        y(2)=0.0
        y(3)=0.0
        y(4)=0.0
        y(5)=refpt(5)
        y(6)=refpt(6)
        y(7)=1.0
        y(8)=0.0
        y(9)=0.0
        y(10)=1.0
        y(11)=1.0
        y(12)=0.0
        y(13)=0.0
        y(14)=1.0
        y(15)=1.0
        y(16)=0.0
        y(17)=0.0
        y(18)=1.0
        h=tau/mpstp
        t0=t
        gi=-refpt(6)
        betai=sqrt(gi**2-1.)/gi
        ui=gi*betai
        squi=sqrt(ui)
        sqi3=sqrt(ui)**3

        dlti=0.0
        thli=0.0

        call rk6i_Dipole(h,mpstp,t0,y,18,this,Bchg,Bmass)

        refpt(5)=y(5)
        refpt(6)=y(6)
        gf=-refpt(6)
        betaf=sqrt(gf**2-1.)/gf
        uf=gf*betaf
        squf=sqrt(uf)
        sqf3=sqrt(uf)**3

        tfin = t + tau

        dltf = 0.0
        thlf = 0.0

        xm(1,1)= y(7)*squi/squf+y(9)*squi/squf*dlti
        xm(2,1)=(y(8)-y(7)*dltf)*squi*squf+(y(10)-y(9)*dltf)*squi*squf*&
                 dlti
        xm(1,2)= y(9)/(squi*squf)
        xm(2,2)=(y(10)-y(9)*dltf)*squf/squi
        xm(3,3)= y(11)*squi/squf+y(13)*squi/squf*dlti
        xm(4,3)= &
        (y(12)-y(11)*dltf)*squi*squf+(y(14)-y(13)*dltf)*squi*squf*dlti
        xm(3,4)= y(13)/(squi*squf)
        xm(4,4)=(y(14)-y(13)*dltf)*squf/squi
        xm(5,5)= y(15)*sqi3/sqf3+y(17)*sqi3/sqf3*thli
        xm(6,5)= &
        (y(16)-y(15)*thlf)*sqi3*sqf3+(y(18)-y(17)*thlf)*sqi3*sqf3*thli
        xm(5,6)= y(17)/(sqi3*sqf3)
        xm(6,6)=(y(18)-y(17)*thlf)*sqf3/sqi3
        !print*,"xm: ",xm(1,1),xm(2,1),xm(1,2),xm(2,2),xm(3,3),xm(4,3),xm(4,4)

        end subroutine maplinear_Dipole

        subroutine rk6i_Dipole(h,ns,t,y,nvar,this,Bchg,Bmass)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: ns,nvar
        double precision, intent(inout) :: t
        double precision, intent(in) :: h,Bchg,Bmass
        double precision, dimension(nvar), intent(inout) :: y
        type (Dipole), intent(in) :: this
        double precision, dimension(nvar) :: yt,a,b,c,d,e,f,g,o,p 
        double precision:: tint,tt
        integer :: i
        tint=t
        do i=1,ns
          call intfunc1_Dipole(t,y,f,this,Bchg,Bmass)
          a=h*f
          yt=y+a/9.d0
          tt=t+h/9.d0
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          b=h*f
          yt=y + (a + 3.d0*b)/24.d0
          tt=t+h/6.d0
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          c=h*f
          yt=y+(a-3.d0*b+4.d0*c)/6.d0
          tt=t+h/3.d0
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          d=h*f
          yt=y + (278.d0*a - 945.d0*b + 840.d0*c + 99.d0*d)/544.d0
          tt=t+.5d0*h
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          e=h*f
          yt=y + (-106.d0*a+273.d0*b-104.d0*c-107.d0*d+48.d0*e)/6.d0
          tt = t+2.d0*h/3.d0
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          g=h*f
          yt = y+(110974.d0*a-236799.d0*b+68376.d0*c+ &
                  103803.d0*d-10240.d0*e + 1926.d0*g)/45648.d0
          tt = t + 5.d0*h/6.d0
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          o=h*f
          yt = y+(-101195.d0*a+222534.d0*b-71988.d0*c-  &
                  26109.d0*d-2.d4*e-72.d0*g+22824.d0*o)/25994.d0
          tt = t + h
          call intfunc1_Dipole(tt,yt,f,this,Bchg,Bmass)
          p=h*f
          y = y+(41.d0*a+216.d0*c+27.d0*d+ &
                 272.d0*e+27.d0*g+216.d0*o+41.d0*p)/840.d0
          t=tint+i*h
        enddo

        end subroutine rk6i_Dipole

        subroutine intfunc1_Dipole(t,y,f,this,Bchg,Bmass)
        implicit none
        include 'mpif.h'
        double precision, intent(in) :: t,Bchg,Bmass
        double precision, dimension(:), intent(in) :: y
        double precision, dimension(:), intent(out) :: f
        type (Dipole), intent(in) :: this
        double precision :: gamma0,beta0,gbet,s11,s33,s55
        double precision :: zedge,qmcc,brho,bgrad

        zedge = this%Param(1)
        bgrad = this%Param(2)
        qmcc = Bchg/Bmass

        f(1) = 0.0
        f(2) = 0.0
        f(3) = 0.0
        f(4) = 0.0

        ! synchronous particle:
        gamma0=-y(6)
        beta0=sqrt(gamma0**2-1.)/gamma0
        gbet=sqrt((gamma0-1.0)*(gamma0+1.0))

        f(5)=1.0/(beta0*Scxl)
        f(6)=0.0

        ! matrix elements
        brho=gbet/Clight/qmcc
        s11=bgrad/brho*Scxl
        s33=-bgrad/brho*Scxl
        s55=  0.0

        f(7)=y(8)/Scxl
        f(8)=-s11*y(7)
        f(9)=y(10)/Scxl
        f(10)=-s11*y(9)
        f(11)=y(12)/Scxl
        f(12)=-s33*y(11)
        f(13)=y(14)/Scxl
        f(14)=-s33*y(13)
        f(15)=y(16)/Scxl
        f(16)=-s55*y(15)
        f(17)=y(18)/Scxl
        f(18)=-s55*y(17)

        end subroutine intfunc1_Dipole
!------------------------------------------------------------------------

        !get external field with displacement and rotation errors.
        subroutine  getflderr_Dipole(pos,extfld,this,dx,dy,anglex,angley,&
                                     anglez)
        implicit none
        include 'mpif.h'
        double precision, dimension(4), intent(in) :: pos
        double precision, intent(in) :: dx,dy,anglex,angley,anglez
        type (Dipole), intent(in) :: this
        double precision, dimension(6), intent(out) :: extfld
        double precision:: zz,bx,by,zedge
        double precision, dimension(3) :: temp,tmp

        zedge = this%Param(1)
!        zz = pos(3)-zedge

!        dx = this%Param(6)
!        dy = this%Param(7)
!        anglex = this%Param(8)
!        angley = this%Param(9)
!        anglez = this%Param(10)

        temp(1) = pos(1) - dx
        temp(2) = pos(2) - dy
        tmp(1) = temp(1)*cos(anglez) + temp(2)*sin(anglez)
        tmp(2) = -temp(1)*sin(anglez) + temp(2)*cos(anglez)
        tmp(3) = pos(3) - zedge
        temp(1) = tmp(1)*cos(angley)+tmp(3)*sin(angley)
        temp(2) = tmp(2)
        temp(3) = -tmp(1)*sin(angley)+tmp(3)*cos(angley)
        tmp(1) = temp(1)
        tmp(2) = temp(2)*cos(anglex)+temp(3)*sin(anglex)
        tmp(3) = -temp(2)*sin(anglex)+temp(3)*cos(anglex)
        zz = tmp(3)

        extfld(1) = 0.0
        extfld(2) = 0.0
        extfld(3) = 0.0
        extfld(4) = this%Param(2)
        extfld(5) = this%Param(3)
        extfld(6) = 0.0

        tmp(1) = extfld(4)
        tmp(2) = extfld(5)*cos(anglex)-extfld(6)*sin(anglex)
        tmp(3) = extfld(5)*sin(anglex)+extfld(6)*cos(anglex)
        temp(1) = tmp(1)*cos(angley)-tmp(3)*sin(angley)
        temp(2) = tmp(2)
        temp(3) = tmp(1)*sin(angley)+tmp(3)*cos(angley)
        extfld(4) = temp(1)*cos(anglez) - temp(2)*sin(anglez)
        extfld(5) = temp(1)*sin(anglez) + temp(2)*cos(anglez)
        extfld(6) = temp(3)

        end subroutine getflderr_Dipole
        
        !get external field without displacement and rotation errors.
        subroutine  getfld_Dipole(pos,extfld,this)
        implicit none
        include 'mpif.h'
        double precision, dimension(4), intent(in) :: pos
        type (Dipole), intent(in) :: this
        double precision, dimension(6), intent(out) :: extfld
        double precision:: zz,zedge,z1,z2,z3,z4,xx1,zz1,ss,k1,lengfrg,alpha
        integer :: faceid
 
        zz = pos(3) - this%Param(1)
        !zz = pos(3)
!        print*,"inside Dipole: ",pos(1),pos(2),pos(3),Fcoef(1),&
!                  Fcoef(2),Fcoef(3),Fcoef(4),Fcoef(5),Fcoef(6),zz
 
        faceid = Fcoef(1)+0.01 !switch id of pole face
        !The pole face is characterized by z = a x + b
        !Fcoef(2) is the gamma of the reference particle
        !Fcoef(3)-(10) are the coeficients for the geometry of bend
        extfld = 0.0
        z1 = Fcoef(3)*pos(1) + Fcoef(4)
        z2 = Fcoef(5)*pos(1) + Fcoef(6)
        z3 = Fcoef(7)*pos(1) + Fcoef(8)
        z4 = Fcoef(9)*pos(1) + Fcoef(10)
        if((zz.ge.z1).and.(zz.le.z2)) then
          !inside fringe field region of entrance
          k1 = Fcoef(3)
          !this angle may have opposite sign as the conventional used one.
          alpha = atan(k1)
          xx1 = (pos(1)+pos(3)*k1-Fcoef(4)*k1)/(1.0+k1*k1)
          zz1 = k1*xx1+Fcoef(4)
          ss = sqrt((xx1-pos(1))**2+(zz1-pos(3))**2)
          lengfrg = (Fcoef(6)-Fcoef(4))*cos(alpha)
          extfld(4) = -this%Param(3)*sin(alpha)*pos(2)/lengfrg
          extfld(5) = this%Param(3)*ss/lengfrg
          extfld(6) = this%Param(3)*cos(alpha)*pos(2)/lengfrg
        else if((zz.gt.z2).and.(zz.lt.z3)) then
          !inside the constant field region
          extfld(5) = this%Param(3)
        else if((zz.ge.z3).and.(zz.le.z4)) then
          !inside fringe field region of exit
          k1 = Fcoef(7)
          !this angle may have opposite sign as the conventional used one.
          alpha = atan(k1)
          xx1 = (pos(1)+pos(3)*k1-Fcoef(8)*k1)/(1.0+k1*k1)
          zz1 = k1*xx1+Fcoef(8)
          ss = sqrt((xx1-pos(1))**2+(zz1-pos(3))**2)
          lengfrg = (Fcoef(10)-Fcoef(8))*cos(alpha)
          extfld(4) = this%Param(3)*sin(alpha)*pos(2)/lengfrg
          extfld(5) = this%Param(3)-this%Param(3)*ss/lengfrg
          extfld(6) = -this%Param(3)*cos(alpha)*pos(2)/lengfrg
        endif
 
!        print*,"dipole: ",pos,extfld(5)
        end subroutine getfld_Dipole

       !get external field without displacement and rotation errors.
        subroutine  getfldold2_Dipole(pos,extfld,this)
        implicit none
        include 'mpif.h'
        double precision, dimension(4), intent(in) :: pos
        type (Dipole), intent(in) :: this
        double precision, dimension(6), intent(out) :: extfld
        double precision:: zz,bx,by,zedge,z1,z2
        integer :: faceid

        !zz = pos(3) - this%Param(1)
        zz = pos(3)
!        print*,"inside Dipole: ",pos(1),pos(2),pos(3),Fcoef(1),&
!                  Fcoef(2),Fcoef(3),Fcoef(4),Fcoef(5),Fcoef(6),zz

        faceid = Fcoef(1)+0.01 !switch id of pole face
        !The pole face is characterized by z = a x + b
        !Fcoef(2) is the gamma of the reference particle
        !Fcoef(3)-(6) are the coeficients for the geometry of bend
        extfld = 0.0
        z1 = Fcoef(3)*pos(1) + Fcoef(4)
        z2 = Fcoef(5)*pos(1) + Fcoef(6)
        if((zz.ge.z1).and.(zz.le.z2)) then
            extfld(5) = this%Param(3)
        endif

!        print*,"dipole: ",pos,extfld(5)

        end subroutine getfldold2_Dipole

        !get external field without displacement and rotation errors.
        subroutine  getfldold_Dipole(pos,extfld,this)
        implicit none
        include 'mpif.h'
        double precision, dimension(4), intent(in) :: pos
        type (Dipole), intent(in) :: this
        double precision, dimension(6), intent(out) :: extfld
        double precision:: zz,bx,by,zedge

        extfld(1) = 0.0
        extfld(2) = 0.0
        extfld(3) = 0.0
        extfld(4) = this%Param(2)
        extfld(5) = this%Param(3)
        extfld(6) = 0.0

        end subroutine getfldold_Dipole

        !J.Q. modified 2022. Now particle distribution in ImpactZ coordinates
        !Transfer matrix follows the Transport: K. L. Brown, SLAC-75.
        subroutine Fpol_Dipole(h0,h1,tanphi,tanphib,k1,psi,ptarry1,ang,Nplocal,&
                               gam0,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
        double precision, pointer, dimension(:,:) :: ptarry1
        double precision :: h0,h1,tanphi,tanphib,k1,psi,ang,gam0,qm0
        double precision, dimension(6) :: ptarry2
        double precision :: tanphi2,secphi2,secphi,secphi3,secphib2
        integer :: i
        real*8 :: gamn,gambetz,gambet,beta0

        tanphi2 = tanphi**2
        secphi2 = 1.0 + tanphi2
        secphi = 1.0/cos(ang)
        secphi3 = secphi2*secphi
        secphib2 = 1.+tanphib**2
        beta0 = sqrt(1.0d0-1.0d0/gam0**2)
        gambet =  beta0*gam0

        ptarry2 = 0.0d0

        do i = 1, Nplocal
          ptarry1(1,i) = ptarry1(1,i)*Scxl
          gamn = gam0 - ptarry1(6,i)
          gambetz = sqrt(gamn**2-1.0d0-ptarry1(2,i)**2-&
                         ptarry1(4,i)**2)
          ptarry1(2,i) = ptarry1(2,i)/gambetz
          ptarry1(3,i) = ptarry1(3,i)*Scxl
          ptarry1(4,i) = ptarry1(4,i)/gambetz
          ptarry1(5,i) = -ptarry1(5,i)*beta0*Scxl
          ptarry1(6,i) = -ptarry1(6,i)/beta0/gambet
          ptarry1(6,i) = ptarry1(6,i) - (1.0d0+ptarry1(6,i))* &
                       (ptarry1(7,i)/qm0-1.0d0)/(ptarry1(7,i)/qm0)

          ptarry2(1) = ptarry1(1,i) - 0.5d0*h0*tanphi2*ptarry1(1,i)**2 + &
                     0.5d0*h0*secphi2*ptarry1(3,i)**2
          ptarry2(2) = h0*tanphi*ptarry1(1,i)+ptarry1(2,i)+h0*tanphi2* &
                     ptarry1(1,i)*ptarry1(2,i)+(0.5d0*h0*h1*secphi3+ &
                     k1*tanphi)*ptarry1(1,i)**2-(0.5d0*h0*h1*secphi3+&
                     k1*tanphi-h0**2*tanphi*tanphi2-0.5*h0**2*tanphi)*&
                     ptarry1(3,i)**2 - h0*tanphi2*ptarry1(3,i)*ptarry1(4,i)-&
                     h0*tanphi*ptarry1(1,i)*ptarry1(6,i)
          ptarry2(3) = ptarry1(3,i) + h0*tanphi2*ptarry1(1,i)*ptarry1(3,i)
          ptarry2(4) = -h0*tanphib*ptarry1(3,i)+ptarry1(4,i)-h0*tanphi2*&
                     ptarry1(1,i)*ptarry1(4,i)-h0*secphi2*ptarry1(2,i)*&
                     ptarry1(3,i)-(h0*h1*secphi3+2*k1*tanphi)*ptarry1(1,i)*&
                     ptarry1(3,i)+(h0*tanphi-h0*psi*secphib2)*ptarry1(3,i)*&
                     ptarry1(6,i)
          ptarry2(5) = ptarry1(5,i)
          ptarry2(6) = ptarry1(6,i)

          gambetz = sqrt(gamn**2-1.0d0)/sqrt(ptarry2(2)**2+ptarry2(4)**2+1)
          ptarry1(1,i) = ptarry2(1)/Scxl
          ptarry1(2,i) = ptarry2(2)*gambetz
          ptarry1(3,i) = ptarry2(3)/Scxl
          ptarry1(4,i) = ptarry2(4)*gambetz
          ptarry1(5,i) = -ptarry2(5)/Scxl/beta0
          ptarry1(6,i) = -beta0*gambet*(ptarry2(6)+(1.0d0+ptarry2(6))* &
                       (ptarry1(7,i)/qm0-1.0d0))
        enddo

        end subroutine Fpol_Dipole

        subroutine Bpol_Dipole(h0,h1,tanphi,tanphib,k1,psi,ptarry1,ang,&
                   Nplocal,gam0,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
        double precision, pointer, dimension(:,:) :: ptarry1
        double precision :: h0,h1,tanphi,tanphib,k1,psi,ang,gam0,qm0
        double precision, dimension(6) :: ptarry2
        double precision :: tanphi2,secphi2,secphi,secphi3,secphib2
        integer :: i
        real*8 :: gamn,gambetz,gambet,beta0

        tanphi2 = tanphi**2
        secphi2 = 1.0d0 + tanphi2
        secphi = 1.0d0/cos(ang)
        secphi3 = secphi2*secphi
        secphib2 = 1.+tanphib**2

        ptarry2 = 0.0d0

        beta0 = sqrt(1.0d0-1.0d0/gam0**2)
        gambet =  beta0*gam0

        do i = 1, Nplocal
          ptarry1(1,i) = ptarry1(1,i)*Scxl
          gamn = gam0 - ptarry1(6,i)
          gambetz = sqrt(gamn**2-1.0d0-ptarry1(2,i)**2-&
                         ptarry1(4,i)**2)
          ptarry1(2,i) = ptarry1(2,i)/gambetz
!          ptarry1(2,i) = ptarry1(2,i)/gambet
          ptarry1(3,i) = ptarry1(3,i)*Scxl
          ptarry1(4,i) = ptarry1(4,i)/gambetz
!          ptarry1(4,i) = ptarry1(4,i)/gambet
          ptarry1(5,i) = -ptarry1(5,i)*beta0*Scxl
          ptarry1(6,i) = -ptarry1(6,i)/beta0/gambet
          ptarry1(6,i) = ptarry1(6,i) - (1.0d0+ptarry1(6,i))* &
                       (ptarry1(7,i)/qm0-1.0d0)/(ptarry1(7,i)/qm0)

          ptarry2(1) = ptarry1(1,i) + 0.5d0*h0*tanphi2*ptarry1(1,i)**2 - &
                     0.5d0*h0*secphi2*ptarry1(3,i)**2
          ptarry2(2) = h0*tanphi*ptarry1(1,i)+ptarry1(2,i)-h0*tanphi2* &
                     ptarry1(1,i)*ptarry1(2,i)+(0.5d0*h0*h1*secphi3+ &
                     k1*tanphi-h0**2*tanphi2*tanphi/2)*ptarry1(1,i)**2-&
                     (0.5d0*h0*h1*secphi3+k1*tanphi+h0**2*tanphi*tanphi2/2)*&
                     ptarry1(3,i)**2 + h0*tanphi2*ptarry1(3,i)*ptarry1(4,i)-&
                     h0*tanphi*ptarry1(1,i)*ptarry1(6,i)
          ptarry2(3) = ptarry1(3,i) - h0*tanphi2*ptarry1(1,i)*ptarry1(3,i)
          ptarry2(4) = -h0*tanphib*ptarry1(3,i)+ptarry1(4,i)+h0*tanphi2*&
                     ptarry1(1,i)*ptarry1(4,i)+h0*secphi2*ptarry1(2,i)*&
                     ptarry1(3,i)-(h0*h1*secphi3+2*k1*tanphi-h0**2*secphi2*tanphi)*&
                     ptarry1(1,i)*ptarry1(3,i)+&
                     (h0*tanphi-h0*psi*secphib2)*ptarry1(3,i)*ptarry1(6,i)
          ptarry2(5) = ptarry1(5,i)
          ptarry2(6) = ptarry1(6,i)

          gambetz = sqrt(gamn**2-1.0d0)/sqrt(ptarry2(2)**2+ptarry2(4)**2+1)
          ptarry1(1,i) = ptarry2(1)/Scxl
          ptarry1(2,i) = ptarry2(2)*gambetz
          ptarry1(3,i) = ptarry2(3)/Scxl
          ptarry1(4,i) = ptarry2(4)*gambetz
          ptarry1(5,i) = -ptarry2(5)/Scxl/beta0
          ptarry1(6,i) = -beta0*gambet*(ptarry2(6)+(1.0d0+ptarry2(6))* &
                       (ptarry1(7,i)/qm0-1.0d0))
        enddo

        end subroutine Bpol_Dipole

        subroutine Sectorlinear_Dipole(len,beta,h0,k1,ptarry1,Nplocal,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
        double precision, pointer, dimension(:,:) :: ptarry1
        double precision :: h0,len,beta,k1,qm0
        double precision, dimension(6) :: ptarry2
        double precision :: kx2,kx,cx,sx,dx,j1,ky2,ky,cy,sy,dy,&
                      gambet,gam2,qmrel,gam0,beta0,gamn,gambetz
        integer :: i

        gambet = beta/sqrt(1.0d0-beta**2)
        gam2 = 1.0d0/(1.0d0-beta**2)
        gam0 = sqrt(gam2)
        beta0 = beta

        kx2 = h0**2 + k1
        if(kx2.gt.0.0d0) then
          kx = sqrt(kx2)
          cx = cos(kx*len)
          dx = (1.0d0-cx)/kx2
          sx = sin(kx*len)/kx
        else if(kx2.eq.0.0d0) then
          kx = sqrt(kx2)
          cx = cos(kx*len)
          dx = len**2/2
          sx = len
        else
          kx = sqrt(-kx2)
          cx = cosh(kx*len)
          dx = (1.0-cx)/kx2
          sx = sinh(kx)/kx
        endif
        j1 = (len-sx)/kx2
        ky2 = -k1
        if(ky2.gt.0.0) then
          ky = sqrt(ky2)
          cy = cos(ky*len)
          dy = (1.0-cy)/ky2
          sy = sin(ky*len)/ky
        else if(ky2.eq.0.0d0) then
          ky = sqrt(ky2)
          cy = cos(ky*len)
          dy = len**2/2
          sy = len
        else
          ky = sqrt(-ky2)
          cy = cosh(ky*len)
          dy = (1.0-cy)/ky2
          sy = sinh(ky)/ky
        endif
!        print*,"h0,k1: ",h0,k1,beta,len,kx,cx,dx,sx,ky,cy,dy,sy

        ptarry2 = 0.0d0
        do i = 1, Nplocal
          ptarry1(1,i) = ptarry1(1,i)*Scxl
!          gamn = gam0 - ptarry1(6,i)
!          gambetz = sqrt(gamn**2-1.0d0-ptarry1(2,i)**2-&
!                         ptarry1(4,i)**2)
!          ptarry1(2,i) = ptarry1(2,i)/gambetz
          ptarry1(2,i) = ptarry1(2,i)/gambet
          ptarry1(3,i) = ptarry1(3,i)*Scxl
!          ptarry1(4,i) = ptarry1(4,i)/gambetz
          ptarry1(4,i) = ptarry1(4,i)/gambet
          ptarry1(5,i) = -ptarry1(5,i)*beta0*Scxl
          ptarry1(6,i) = -ptarry1(6,i)/beta0/gambet - &
                         (ptarry1(7,i)-qm0)/qm0

          ptarry2(1) = cx*ptarry1(1,i)+sx*ptarry1(2,i)+&
                     h0*dx*ptarry1(6,i) 
          ptarry2(2) = -kx2*sx*ptarry1(1,i)+cx*ptarry1(2,i)+&
                     h0*sx*ptarry1(6,i) 
          ptarry2(3) = cy*ptarry1(3,i)+sy*ptarry1(4,i)
          ptarry2(4) = -ky2*sy*ptarry1(3,i)+cy*ptarry1(4,i)
! (5) is defined as -v dt = -c beta dt
! see p.147 of F. Iselin paper
          qmrel = (ptarry1(7,i)-qm0)/qm0
          ptarry2(5) = -h0*sx*ptarry1(1,i)-h0*dx*ptarry1(2,i)+&
                     ptarry1(5,i) - h0**2*j1*ptarry1(6,i) + &
                     len/gam2*(ptarry1(6,i)+qmrel)
! Transport defines (5) as path differnce which is v dt
!          ptarry2(5) = h0*sx*ptarry1(1,i)+h0*dx*ptarry1(2,i)+&
!                     ptarry1(5,i) + h0**2*j1*ptarry1(6,i)
          ptarry2(6) = ptarry1(6,i)

!          gambetz = sqrt(gamn**2-1.0d0)/sqrt(ptarry2(2)**2+ptarry2(4)**2+1)
          ptarry1(1,i) = ptarry2(1)/Scxl
!          ptarry1(2,i) = ptarry2(2)*gambetz
          ptarry1(2,i) = ptarry2(2)*gambet
          ptarry1(3,i) = ptarry2(3)/Scxl
!          ptarry1(4,i) = ptarry2(4)*gambetz
          ptarry1(4,i) = ptarry2(4)*gambet
          ptarry1(5,i) = -ptarry2(5)/Scxl/beta0
          ptarry1(6,i) = -beta0*gambet*(ptarry2(6)+(ptarry1(7,i)-qm0)/qm0)
        enddo

        end subroutine Sectorlinear_Dipole

        !B. Li added the 2nd order map
        !ref: Brown_1982_SlacPub-75
        subroutine Sector_Dipole(len,beta0,h0,k1,ptarry1,Nplocal,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
        double precision, pointer, dimension(:,:) :: ptarry1
        double precision :: h0,len,beta0,k1,qm0,qmrel
        double precision, dimension(6) :: ptarry2
        integer :: i
        real*8 :: gam0,gam2,gambet
        real*8 :: R11,R12,R16,R21,R22,R26,R51,R52,R56
        real*8 :: T111,T112,T116,T122,T126,T166,T144
        real*8 :: T216,T222,T266,T244,T314,T324,T346
        real*8 :: T526,T522,T544
        real*8 :: theta, rho
        real*8 :: x0,xp0,y0,yp0,z0,eta
        real*8 :: gambeti,gami,gambetx,gambety,gambetz,xp,yp        

        !print*,"non-linear map for Dipole."
        !right now, sector dipole only has dipole filed, no quad filed
        !K1=0, for K1.ne.0, map too complicated, add in future
        rho = 1.0d0/h0;
        theta = len*h0

        R11 = cos(theta)
        R12 = rho*sin(theta)
        R16 = rho*(1.0d0-cos(theta))
        R21 = -sin(theta)/rho
        R22 = cos(theta)
        R26 = sin(theta)
        R51 = -R26
        R52 = -R16
        R56 = rho*(sin(theta)-beta0**2*theta)
        T111 = -sin(theta)**2/(2.0d0*rho)
        T112 = sin(theta)*cos(theta)
        T116 = sin(theta)**2
        T122 = rho*cos(theta)*sin(theta/2.0d0)**2
        T126 = -rho*sin(theta)*(-1.0d0+cos(theta))
        T166 = -rho*sin(theta)**2/2.0d0
        T144 = rho*(-1.0d0+cos(theta))/2.0d0
        T216 = sin(theta)/rho
        T222 = -sin(theta)/2.0d0
        T266 = -sin(theta)
        T244 = -sin(theta)/2.0d0
        T314 = sin(theta)
        T324 = 2.0d0*rho*sin(theta/2.0d0)**2
        T346 = rho*(theta-sin(theta))

        T522= -0.5d0*rho*sin(theta)
        T544= T522   !bbl, I think T544 should be 0, but ELEGANT map 
                     !gives T522 value
        T526=rho*(cos(theta)-1.0d0)

        !reference particle information
        gambet = beta0/sqrt(1.0d0-beta0**2)
        gam2 = 1.0d0/(1.0d0-beta0**2)
        gam0 = sqrt(gam2)
        ptarry2 = 0.0d0
        do i = 1, Nplocal
          gami = -ptarry1(6,i)+gam0
          gambeti = sqrt(gami**2-1.0d0)
          gambetx = ptarry1(2,i)
          gambety = ptarry1(4,i)
          gambetz = sqrt(gambeti**2-gambetx**2-gambety**2) 

          !transform to geometry phase space (x,xp,y,yp,z,eta)
          x0     =  ptarry1(1,i)*Scxl
          xp0    =  ptarry1(2,i)/gambetz
          y0     =  ptarry1(3,i)*Scxl
          yp0    =  ptarry1(4,i)/gambetz
          z0     = -ptarry1(5,i)*beta0*Scxl
          eta    = -ptarry1(6,i)/beta0/gambet
          eta    = eta-(1.0d0+eta)*(ptarry1(7,i)/qm0-1.0d0)/(ptarry1(7,i)/qm0)
          !applying transfer map up to 2nd order
          ptarry2(1) = R11*x0 +R12*xp0 +R16*eta &
              +T111*x0**2 +T112*x0*xp0 +T116*x0*eta &
              +T122*xp0**2 +T126*xp0*eta +T166*eta**2 +T144*yp0**2
          ptarry2(2) = R21*x0 +R22*xp0 +R26*eta &
              +T216*x0*eta +T222*xp0**2 +T266*eta**2 +T244*yp0**2
          ptarry2(3) = y0 +len*yp0 +T314*x0*yp0 +T324*xp0*yp0 +T346*yp0*eta
          ptarry2(4) = yp0
          ptarry2(5) = R51*x0+R52*xp0+z0+R56*eta &
                       +T522*xp0**2+T544*yp0**2+T526*xp0*eta
          !the velocity term len/gam2 of R56 follows the true momentum
          ptarry2(5) = ptarry2(5) - len/gam2*(ptarry1(6,i)/beta0/gambet+eta)
          ptarry2(6) = eta

          xp=ptarry2(2)
          yp=ptarry2(4)
          gambetz = gambeti/sqrt(xp**2+yp**2+1.0d0)           

          ptarry1(1,i) = ptarry2(1)/Scxl
          ptarry1(2,i) = ptarry2(2)*gambetz
          ptarry1(3,i) = ptarry2(3)/Scxl
          ptarry1(4,i) = ptarry2(4)*gambetz
          ptarry1(5,i) = -ptarry2(5)/Scxl/beta0
          ptarry1(6,i) = -beta0*gambet*(ptarry2(6)+(1.0d0+ptarry2(6))* &
                       (ptarry1(7,i)/qm0-1.0d0))
        enddo

        end subroutine Sector_Dipole

        !Transfer map follows the K. Hwang and S. Y. Lee's fringe field model, PRAB paper.
        !here, k0,k4,k5,k6 are set to zeros; k2 = fint
        subroutine Fpolhwlee_Dipole(h0,h1,k3,hgap,fint,ang,ptarry1,Nplocal,gam0,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
        double precision, pointer, dimension(:,:) :: ptarry1
        double precision :: h0,h1,ang,hgap,fint,k3,gam0,qm0
        double precision, dimension(6) :: ptarry2
        double precision :: tanphi,tanphi2,tanphi3,sinphi2,secphi2,secphi,secphi3
        integer :: i
        real*8 :: gambet2,gambet,beta0,x,px,y,py,ivonepdel,omega,z
        real*8, dimension(9) :: c
        real*8 :: qmr

        sinphi2 = sin(ang)*sin(ang)
        tanphi = tan(ang)
        tanphi2 = tanphi**2
        tanphi3 = tanphi**3

        secphi = 1.0d0/cos(ang)
        secphi2 = secphi**2
        secphi3 = secphi2*secphi

        beta0 = sqrt(1.0d0-1.0d0/gam0**2)
        gambet =  gam0*beta0
        gambet2 =  gam0*beta0**2

        c(1) = h0*tanphi
        c(2) = h0*tanphi2
        c(3) = h0**2*tanphi3
        c(4) = h0*secphi2
        c(5) = h0**2*tanphi*secphi2
        c(6) = h0**2*secphi3*(1.0d0+sinphi2)*fint*hgap
        c(7) = h1*tanphi
        c(8) = h0**2*secphi
        c(9) = h0**2*secphi3

        ptarry2 = 0.0d0

        do i = 1, Nplocal
          !charge ratio qmr: reference-charge orbit with momenta / qmr
          qmr = ptarry1(7,i)/qm0
          x = ptarry1(1,i)*Scxl
          px = ptarry1(2,i)/gambet/qmr
          y = ptarry1(3,i)*Scxl
          py = ptarry1(4,i)/gambet/qmr
          z = -ptarry1(5,i)*Scxl*beta0

          !1+delta
          !ivonepdel = 1.0d0/(1.0d0-ptarry1(6,i)/gambet2)
          ivonepdel = qmr/(1.0d0-ptarry1(6,i)/gambet2)

          ptarry2(1) = x + 0.5d0*(-c(2)*x**2 + c(4)*y**2)*ivonepdel

          ptarry2(2) = px + c(1)*x+c(2)*(x*px-y*py)*ivonepdel + &
                    0.5d0*y**2*(h0*c(1)+2*c(3))*ivonepdel + &
                    c(7)*(x**2-y**2)*ivonepdel

          ptarry2(3) = y + c(2)*x*y*ivonepdel

          ptarry2(4) = py + y*(-c(1) + c(6)*ivonepdel) - &
                            x*py*c(2)*ivonepdel-y*px*c(4)*ivonepdel + &
                            k3*y**3/hgap*ivonepdel*(2.0d0/3.0d0*c(8)-4.0d0/3.0d0*c(9)) - &
                            2*x*y*c(7)*ivonepdel 

          omega = (x**2-y**2)*c(1)/2 + y**2*c(6)*ivonepdel/2+x**3*(4*c(7)-c(3))*ivonepdel/12+&
                x*y**2*(-4*c(7)+c(1)*c(4))*ivonepdel/4+(x**2*px-2*x*y*py)*c(2)*ivonepdel/2-&
                y**2*px*c(4)*ivonepdel/2 + k3*y**4*(4*c(8)-8*c(9))/hgap
          ptarry2(5) = z + (omega-(x**2-y**2)*c(1)/2)*ivonepdel

          ptarry1(1,i) = ptarry2(1)/Scxl
          ptarry1(2,i) = ptarry2(2)*gambet*qmr
          ptarry1(3,i) = ptarry2(3)/Scxl
          ptarry1(4,i) = ptarry2(4)*gambet*qmr
          ptarry1(5,i) = -ptarry2(5)/Scxl/beta0
        enddo

        end subroutine Fpolhwlee_Dipole

        subroutine Bpolhwlee_Dipole(h0,h1,k3,hgap,fint,ang,ptarry1,Nplocal,gam0,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
        double precision, pointer, dimension(:,:) :: ptarry1
        double precision :: h0,h1,ang,hgap,fint,k3,gam0,qm0
        double precision, dimension(6) :: ptarry2
        double precision :: tanphi,tanphi2,tanphi3,sinphi2,secphi2,secphi,secphi3
        integer :: i
        real*8 :: gambet2,gambet,beta0,x,px,y,py,omega,ivonepdel,z,qmr
        real*8, dimension(9) :: c

        sinphi2 = sin(ang)*sin(ang)
        tanphi = tan(ang)
        tanphi2 = tanphi**2
        tanphi3 = tanphi**3

        secphi = 1.0d0/cos(ang)
        secphi2 = secphi**2
        secphi3 = secphi2*secphi

        beta0 = sqrt(1.0d0-1.0d0/gam0**2)
        gambet =  gam0*beta0
        gambet2 =  gam0*beta0**2

        c(1) = h0*tanphi
        c(2) = h0*tanphi2
        c(3) = h0**2*tanphi3
        c(4) = h0*secphi2
        c(5) = h0**2*tanphi*secphi2
        c(6) = h0**2*secphi3*(1.0d0+sinphi2)*fint*hgap
        c(7) = h1*tanphi
        c(8) = h0**2*secphi
        c(9) = h0**2*secphi3

        ptarry2 = 0.0d0

        do i = 1, Nplocal
          !charge ratio qmr: reference-charge orbit with momenta / qmr
          qmr = ptarry1(7,i)/qm0
          x = ptarry1(1,i)*Scxl
          px = ptarry1(2,i)/gambet/qmr
          y = ptarry1(3,i)*Scxl
          py = ptarry1(4,i)/gambet/qmr
          z = -ptarry1(5,i)*Scxl*beta0

          !ivonepdel = 1.0d0/(1.0d0-ptarry1(6,i)/gambet2)
          ivonepdel = qmr/(1.0d0-ptarry1(6,i)/gambet2)

          ptarry2(1) = x + 0.5d0*h0*(tanphi2*x**2 - &
                     secphi2*y**2)*ivonepdel

          ptarry2(2) = px + h0*tanphi*x-h0*tanphi2*(x*px-y*py)*ivonepdel - &
                       0.5d0*h0**2*(x**2+y**2)*tanphi3*ivonepdel + &
                       h1*tanphi*(x**2-y**2)*ivonepdel

          ptarry2(3) = y - h0*tanphi2*x*y*ivonepdel

          ptarry2(4) = py + y*(-h0*tanphi + h0**2*(1.0d0+sinphi2)*secphi3*fint*hgap*ivonepdel) + &
                            (x*py+y*px)*h0*tanphi2*ivonepdel+y*px*h0*ivonepdel+x*y*h0**2*secphi2*tanphi*ivonepdel + &
                            k3*y**3*h0**2/hgap*ivonepdel*(2.0d0/3.0d0*secphi-4.0d0/3.0d0*secphi3) - &
                             2*x*y*h1*tanphi*ivonepdel         

          omega = (x**2-y**2)*c(1)/2 + y**2*c(6)*ivonepdel/2+x**3*(4*c(7)-c(3))*ivonepdel/12+&
          x*y**2*(-4*c(7)+c(1)*c(4))*ivonepdel/4-(x**2*px-2*x*y*py)*c(2)*ivonepdel/2+&
          y**2*px*c(4)*ivonepdel/2 + k3*y**4*(4*c(8)-8*c(9))/hgap
          ptarry2(5) = z + (omega-(x**2-y**2)*c(1)/2)*ivonepdel

          ptarry1(1,i) = ptarry2(1)/Scxl
          ptarry1(2,i) = ptarry2(2)*gambet*qmr
          ptarry1(3,i) = ptarry2(3)/Scxl
          ptarry1(4,i) = ptarry2(4)*gambet*qmr
          ptarry1(5,i) = -ptarry2(5)/Scxl/beta0
        enddo

        end subroutine Bpolhwlee_Dipole

! The following implement a kick-bend-kick model of Etienne Forest for an
! ideal sector + V(k1,...) component. Here, the bend model is exact solution
! of Hamliton equation 2.71 in Rob Ryne's USPAS note.
!here, b0 carry the sign of the field,particle b0 = qB0/p_0, k1 = qB1/p_0.
!for different charge state inside the beam, b0 and k1 need to be adjusted.
        subroutine exactSector_Dipole(len,beta0,b01,rho,k10,ptarry1,Nplocal,qm0)
        implicit none
        include 'mpif.h'
        integer, intent(in) :: Nplocal
!        double precision, dimension(6,Nplocal) :: ptarry1
        double precision, pointer, dimension(:,:) :: ptarry1
        real*8 :: len,beta0,b01,rho,qm0,k1,k10
        double precision, dimension(6) :: tmpt
        real*8 :: h0,gambet0,theta,gamma0,pz,pxl,dpxl,xl,yl,tl,th1,th2,&
                  tmp1,pxhlf,pyhlf,gam0,gam,gambet00,b0,pz1,qmr
       
        integer :: i

        gambet0 = beta0/sqrt(1.0d0-beta0**2)
        gam0 = 1.0d0/sqrt(1.0d0-beta0**2)
        theta = len/rho
        h0 = 1.d0/rho

!        print*,"rho: ",len,rho,b0,k1,ptarry1(1:6,1)
        !k1 = 0.0d0
        gambet00 = gambet0

!        gambet0 = 1.0d0
!        Scxl = 1.0d0

        do i = 1, Nplocal

! coordinate transformation from the IMPACT to the MAD/MaryLie coordinate.
          tmpt(1) = ptarry1(1,i)*Scxl
          tmpt(2) = ptarry1(2,i)/gambet0
          tmpt(3) = ptarry1(3,i)*Scxl
          tmpt(4) = ptarry1(4,i)/gambet0
          tmpt(5) = -ptarry1(5,i)*Scxl

          qmr = ptarry1(7,i)/qm0
          b0 = b01*qmr
          k1 = k10*qmr

          tmpt(6) = -ptarry1(6,i)/gambet0

! apply half thin lens kick from k1, from MaryLie manual paper...
          pxhlf = tmpt(2) - k1*(tmpt(1)+h0*(3.0d0*tmpt(1)**2+&
                  tmpt(3)**2)/8.0d0-h0**2*&
                 (3*tmpt(1)**3+tmpt(1)*tmpt(3)**2)/16)*len/2
          pyhlf = tmpt(4) + k1*(tmpt(3)-h0*tmpt(1)*tmpt(3)/4+&
                  h0**2*(tmpt(3)*tmpt(1)**2-tmpt(3)**3)/16)*len/2
          tmpt(2) = pxhlf
          tmpt(4) = pyhlf

! the following is the exact solution to the ideal sector bend
          pz = dsqrt(1.0d0+2.0d0*tmpt(6)/beta0+tmpt(6)**2- &
               tmpt(2)**2-tmpt(4)**2)
          pxl = tmpt(2)*dcos(theta)+(pz-b0*(rho+tmpt(1)))*dsin(theta)
          dpxl = -tmpt(2)*dsin(theta)/rho+(pz-b0*(rho+tmpt(1)))*dcos(theta)/rho
          pz1 = dsqrt(1.0d0+2.0d0*tmpt(6)/beta0+tmpt(6)**2- &
               pxl**2-tmpt(4)**2)
          xl = rho/b0*(pz1/rho-dpxl-b0)
          tmp1 = dsqrt(1.0d0+2.0d0*tmpt(6)/beta0+tmpt(6)**2-tmpt(4)**2)
          th1 = dasin(tmpt(2)/tmp1)
          th2 = dasin(pxl/tmp1)
          yl = tmpt(3)+ tmpt(4)*len/(b0*rho)+tmpt(4)/b0*(th1-th2)
          tl = tmpt(5)-tmpt(6)*len/(b0*rho)-(1.0d0/beta0+tmpt(6))/b0*(th1-th2) + (qmr-1.0d0)/qmr*len/beta0

!          print*,"th: ",th1,th2,tmpt(5),tmpt(6),len,b0,rho,beta0
          tmpt(1) = xl
          tmpt(2) = pxl
          tmpt(3) = yl
          tmpt(5) = tl

! apply another half thin lens kick from k1,...
          pxhlf = tmpt(2) - k1*(tmpt(1)+h0*(3.0d0*tmpt(1)**2+&
                  tmpt(3)**2)/8.0d0-h0**2*&
                  (3*tmpt(1)**3+tmpt(1)*tmpt(3)**2)/16)*len/2
          pyhlf = tmpt(4) + k1*(tmpt(3)-h0*tmpt(1)*tmpt(3)/4+&
                  h0**2*(tmpt(3)*tmpt(1)**2-tmpt(3)**3)/16)*len/2
          tmpt(2) = pxhlf
          tmpt(4) = pyhlf

! coordinate transformation from the MAD to the IMPACT coordinate.
          ptarry1(1,i) = tmpt(1)/Scxl
          ptarry1(2,i) = tmpt(2)*gambet0
          ptarry1(3,i) = tmpt(3)/Scxl
          ptarry1(4,i) = tmpt(4)*gambet0
          ptarry1(5,i) = -tmpt(5)/Scxl
          !ptarry1(6,i) = qmrel-tmpt(6)*gambet0
        enddo

        end subroutine exactSector_Dipole
      end module Dipoleclass
