#include "../../../include/crystalPlasticity.h"

//////////////////////////////////////////////////////////////////////////
//calculatePlasticity.cc numerically integrates the constitive model.
//This calculatePlasticity.cc is based on the following crystal plasticity model:
//L. Anand, M. Kothari, A computational procedure for rate independent crystal plasticity,
// J. Mech. Phys. Solids, 44 (1996), pp. 525-558.
//This is a more stable but slower version of this model compared to the
//calculatePlasticity.cc available in plasticity/src/materialModels/crystalPlasticity/MaterialModels/RateIndependentModel folder.
//////////////////////////////////////////////////////////////////////////

template <int dim>
void crystalPlasticity<dim>::calculatePlasticity(unsigned int cellID,
  unsigned int quadPtID, unsigned int StiffnessCalFlag)
  {

    multiphaseInit(cellID,quadPtID);
    // Thermal input: prescribed uniform temperature at the start (theta_n) and end (theta_{n+1}) of
    // this increment, and the stiffness and slip parameters at theta_{n+1} (backward Euler).
    // totalLoadFactor is advanced only after updateAfterIncrement, so these hold for all Newton
    // iterations and for the re-integration.
    double temperatureT=0.0, temperatureTau=0.0;
    if(this->userInputs.temperatureFlag){
      temperatureT=interpolationTemp(this->totalLoadFactor*this->delT);
      temperatureTau=interpolationTemp((this->totalLoadFactor+this->loadFactorSetByModel)*this->delT);
      assembleThermalStiffness(temperatureTau,elasticStiffnessMatrix);
      for (unsigned int i=0;i<n_slip_systems;i++){
        saturationStress[i]=slipFamilyValue(i,this->userInputs.sSBas,this->userInputs.sSPri,this->userInputs.sSPyr,temperatureTau);
        initialHardeningModulus[i]=slipFamilyValue(i,this->userInputs.h0Bas,this->userInputs.h0Pri,this->userInputs.h0Pyr,temperatureTau);
      }
    }

    F_tau=F; // Deformation Gradient
    FullMatrix<double> FE_t(dim,dim),FP_t(dim,dim);  //Elastic and Plastic deformation gradient
    Vector<double> s_alpha_t(n_Tslip_systems); // Slip resistance
    Vector<double> W_kh_t(n_Tslip_systems); // Backstress
    Vector<double> rot1(dim);// Crystal orientation (Rodrigues representation)

    // Tolerance
    double tol1=this->userInputs.modelStressTolerance;
    std::cout.precision(16);

    FE_t=Fe_conv[cellID][quadPtID];
    FP_t=Fp_conv[cellID][quadPtID];

    for (unsigned int i = 0;i<n_Tslip_systems;i++) {
      s_alpha_t[i]=s_alpha_conv[cellID][quadPtID][i];
      W_kh_t[i] = W_kh_conv[cellID][quadPtID][i];
    }

    if(this->userInputs.temperatureFlag){
      // Additive rule: s = s0(theta) + accumulated hardening, so a temperature change shifts s by
      // s0(theta_{n+1}) - s0(theta_n). While a point is elastic this gives s = s0(theta) exactly.
      // Slip systems only; twin resistances are not temperature dependent.
      for (unsigned int i=0;i<n_slip_systems;i++){
        s_alpha_t[i]+=slipFamilyValue(i,this->userInputs.s0Bas,this->userInputs.s0Pri,this->userInputs.s0Pyr,temperatureTau)
                     -slipFamilyValue(i,this->userInputs.s0Bas,this->userInputs.s0Pri,this->userInputs.s0Pyr,temperatureT);
      }
    }

    rot1=rot_conv[cellID][quadPtID];



    // Rotation matrix of the crystal orientation
    FullMatrix<double> rotmat(dim,dim);
    rotmat=0.0;
    odfpoint(rotmat,rot1);

    // Thermal deformation gradient F_theta = R diag(lambda) R^T (R: crystal -> sample, as for the
    // Schmid tensors). Only its inverse and determinant are needed. Identity when thermal is off.
    FullMatrix<double> FthetaInv(dim,dim), FpThetaInv(dim,dim);
    double Jtheta=1.0;
    FthetaInv=IdentityMatrix(dim);
    if(this->userInputs.temperatureFlag){
      FullMatrix<double> lambdaInv(dim,dim), RlambdaInv(dim,dim);
      lambdaInv=0.0;
      for (unsigned int i=0;i<dim;i++){
        double lambda=thermalStretch(i,temperatureTau);
        lambdaInv[i][i]=1.0/lambda;
        Jtheta*=lambda;
      }
      rotmat.mmult(RlambdaInv,lambdaInv);
      RlambdaInv.mTmult(FthetaInv,rotmat);
    }

    FullMatrix<double> temp(dim,dim),temp1(dim,dim),temp2(dim,dim),temp3(dim,dim),temp4(dim,dim),temp5(dim,dim),temp6(dim,dim); // Temporary matrices
    FullMatrix<double> T_tau(dim,dim),P_tau(dim,dim);
    FullMatrix<double> Fpn_inv(dim,dim),FE_tau_trial(dim,dim),F_trial(dim,dim),CE_tau_trial(dim,dim),FP_t2(dim,dim),Ee_tau_trial(dim,dim);

    FullMatrix<double> Dmat2(2*dim,2*dim),TM(dim*dim,dim*dim);
    Vector<double> vec1(2*dim),vec2(dim*dim);

    elasticmoduli(Dmat2, rotmat, elasticStiffnessMatrix);

    //Elastic Stiffness Matrix Dmat
    Dmat.reinit(6, 6); Dmat = 0.0;

    for (unsigned int i = 0;i<6;i++) {
      for (unsigned int j = 0;j<6;j++) {
        Dmat[i][j] = Dmat2[i][j];
      }
    }


    for (unsigned int i = 0;i<6;i++) {
      for (unsigned int j = 3;j<6;j++) {
        Dmat[i][j] = 2 * Dmat[i][j];
      }
    }

    vec1(0)=0;vec1(1)=5;vec1(2)=4;vec1(3)=1;vec1(4)=3;vec1(5)=2;
    vec2(0)=0;vec2(1)=5;vec2(2)=4;vec2(3)=5;vec2(4)=1;vec2(5)=3;vec2(6)=4;vec2(7)=3;vec2(8)=2;

    for(unsigned int i=0;i<9;i++){
      for(unsigned int j=0;j<9;j++){
        TM[i][j]=Dmat2(vec2(i),vec2(j));
      }
    }

    // Calculation of Schmid Tensors  and B= symm(FE_tau_trial'*FE_tau_trial*S_alpha)
    FullMatrix<double> SCHMID_TENSOR1(n_Tslip_systems*dim,dim),B(n_Tslip_systems*dim,dim);
    Vector<double> m1(dim),n1(dim);

    for (unsigned int i = 0;i<n_Tslip_systems;i++) {
      for (unsigned int j = 0;j<dim;j++) {
        m1(j) = m_alpha[i][j];
        n1(j) = n_alpha[i][j];
      }

      temp = 0.0;
      temp2 = 0.0;
      for (unsigned int j = 0;j<dim;j++) {
        for (unsigned int k = 0;k<dim;k++) {
          temp[j][k] = m1(j)*n1(k);
        }
      }
      //convert the Shmitch tensor to Sample coordinates
      rotmat.mmult(temp2, temp);
      temp2.mTmult(temp, rotmat);
      for (unsigned int j = 0;j<dim;j++) {
        for (unsigned int k = 0;k<dim;k++) {

          SCHMID_TENSOR1[dim*i + j][k] = temp[j][k];
        }
      }
      CE_tau_trial.mmult(temp2, temp);
      temp2.symmetrize();
      for (unsigned int j = 0;j<dim;j++) {
        for (unsigned int k = 0;k<dim;k++) {
          B[dim*i + j][k] = 2 * temp2[j][k];
        }
      }
    }



    Vector<double> s_alpha_tau;
    Vector<double> W_kh_tau;
    Vector<double> s_beta(n_Tslip_systems),h_beta(n_Tslip_systems),delh_beta_dels(n_Tslip_systems);
    FullMatrix<double> h_alpha_beta_t(n_Tslip_systems,n_Tslip_systems),A(n_Tslip_systems,n_Tslip_systems);
    FullMatrix<double> del_FP(dim,dim);
    FullMatrix<double> A_PA;
    Vector<double> active;
    Vector<double> PA, PA_temp(1);
    Vector<double> resolved_shear_tau_trial(n_Tslip_systems),b(n_Tslip_systems),resolved_shear_tau(n_Tslip_systems);
    Vector<double> x_beta_old(n_Tslip_systems);

    Vector<double> x_beta(n_Tslip_systems);

    FullMatrix<double> PK1_Stiff(dim*dim,dim*dim);

    FullMatrix<double> delFp_delF(dim*dim,dim*dim),delFp_delF2(dim*dim,dim*dim),delFp_delF_prev(dim*dim,dim*dim),dels_delF(n_Tslip_systems,dim*dim),dels_delF_prev(n_Tslip_systems,dim*dim),A2;
    FullMatrix<double> delFe_delF(dim*dim,dim*dim),delEtrial_delF(dim*dim,dim*dim),deltau_delF(dim*dim,dim*dim),delT_delF(dim*dim,dim*dim),delb_delF,delgamma_delF,S_PA,A_ds(n_Tslip_systems,n_Tslip_systems),delgamma_delF2(n_Tslip_systems,dim*dim),delTstar_delF(dim*dim,dim*dim);
    FullMatrix<double> Ce_tau(dim,dim),T_star_tau(dim,dim);
    FullMatrix<double> T_star_tau_trial(dim,dim),diff_FP(dim,dim);

    double det_FE_tau,det_F_tau, det_FP_tau;
    unsigned  int n_PA=0;	// Number of active slip systems


    FP_tau=FP_t;
    FE_tau.reinit(dim,dim);
    Fpn_inv=0.0; Fpn_inv.invert(FP_t);
    //F_tau.mmult(FE_tau,Fpn_inv);
    Fpn_inv.mmult(FpThetaInv,FthetaInv);
    F_tau.mmult(FE_tau,FpThetaInv);
    s_alpha_tau=s_alpha_t;
    W_kh_tau = W_kh_t;

    delFp_delF=0.0;
    dels_delF=0.0;

    unsigned int iter1=1;
    unsigned int flag2=0;

    while (iter1) {

      if(iter1>this->userInputs.modelMaxSlipSearchIterations){
        flag2=1;
        break;
      }

      FP_t2=FP_tau;
      Fpn_inv=0.0; Fpn_inv.invert(FP_t2);
      Fpn_inv.mmult(FpThetaInv,FthetaInv);
      FE_tau_trial=0.0;
      F_trial=0.0;
      //F_tau.mmult(FE_tau_trial,Fpn_inv);F_trial = FE_tau_trial;
      F_tau.mmult(FE_tau_trial,FpThetaInv);F_trial = FE_tau_trial;

      temp.reinit(dim,dim); temp=0.0;
      temp=FE_tau_trial;
      FE_tau_trial.Tmmult(CE_tau_trial,temp);
      Ee_tau_trial=CE_tau_trial;
      temp=IdentityMatrix(dim);
      for(unsigned int i=0;i<dim;i++){
        for(unsigned int j=0;j<dim;j++){
          Ee_tau_trial[i][j] = 0.5*(Ee_tau_trial[i][j]-temp[i][j]);
        }
      }




      //% % % % % STEP 2 % % % % %
      // Calculate the trial stress T_star_tau_trial
      Vector<double> tempv1(6),tempv2(6);
      tempv1=0.0;
      Dmat.vmult(tempv1, vecform(Ee_tau_trial));
      matform(T_star_tau_trial,tempv1);
      T_star_tau.equ(1.0,T_star_tau_trial);

      det_FE_tau=FE_tau.determinant();
      temp.reinit(dim,dim); FE_tau.mmult(temp,T_star_tau_trial);
      temp.equ(1.0/det_FE_tau,temp); temp.mTmult(T_tau,FE_tau);
      det_F_tau=F_tau.determinant();
      temp2.reinit(dim,dim);
      temp.invert(F_tau); T_tau.mTmult(temp2,temp);


      //P_tau.equ(det_FE_tau,temp2);
      P_tau.equ(det_F_tau,temp2);


      //% % % % % STEP 3 % % % % %
      // Calculate the trial resolved shear stress resolved_shear_tau_trial for each slip system

      resolved_shear_tau_trial=0.0;
      CE_tau_trial.mmult(temp,T_star_tau_trial);

      n_PA=0;

      for(unsigned int i=0;i<n_Tslip_systems;i++){

        for (unsigned int j=0;j<dim;j++){
          for (unsigned int k=0;k<dim;k++){
            resolved_shear_tau_trial(i)+=temp[j][k]*SCHMID_TENSOR1[dim*i+j][k];
          }
        }

        if (i > n_slip_systems - 1) {
          if ((resolved_shear_tau_trial(i)-W_kh_tau(i)) < 0)
          resolved_shear_tau_trial(i) = W_kh_tau(i);
        }

        //% % % % % STEP 4 % % % % %
        //Determine the set set of the n potentially active slip systems
        b(i)=fabs(resolved_shear_tau_trial(i)- W_kh_tau(i))-s_alpha_tau(i);
        if( b(i)>=tol1){
          if(n_PA==0){
            n_PA=n_PA+1;
            PA.reinit(n_PA);
            PA(0)=i;
          }
          else{
            PA_temp=PA;
            n_PA=n_PA+1;
            PA.reinit(n_PA);
            for (unsigned int j=0;j<(n_PA-1);j++){
              PA(j)=PA_temp(j);
            }
            PA(n_PA-1)=i;
            PA_temp.reinit(n_PA);     //%%%%% Potentially active slip systems
          }
        }
      }

      for(unsigned int i=0;i<n_Tslip_systems;i++){
          resolved_shear_tau(i)=resolved_shear_tau_trial(i);
      }

      if(n_PA==0)
      break;


      //% % % % % STEP 5 % % % % %
      //Calculate the shear increments from the consistency condition
      s_beta=s_alpha_tau;


      for (unsigned int i = 0;i<n_slip_systems;i++) {
        h_beta(i) = initialHardeningModulus[i] * pow((1 - s_beta(i) / saturationStress[i]), powerLawExponent[i]);
      }


      for (unsigned int i = 0;i<n_twin_systems;i++) {
        h_beta(n_slip_systems + i) = initialHardeningModulusTwin[i] * pow((1 - s_beta(n_slip_systems + i) / saturationStressTwin[i]), powerLawExponentTwin[i]);
      }


      for(unsigned int i=0;i<n_Tslip_systems;i++){
        for(unsigned int j=0;j<n_Tslip_systems;j++){
          h_alpha_beta_t[i][j] = q[i][j]*h_beta(j);
          A[i][j]=h_alpha_beta_t[i][j];
        }
      }

      // Calculate the Stiffness Matrix A
      for(unsigned int i=0;i<n_Tslip_systems;i++){
        for(unsigned int j=0;j<n_Tslip_systems;j++){
          temp1.reinit(dim,dim); temp1=0.0;

          for(unsigned int k=0;k<dim;k++){
            for(unsigned int l=0;l<dim;l++){
              temp[k][l]=SCHMID_TENSOR1(dim*j+k,l);
            }
          }
          temp2.reinit(dim,dim); CE_tau_trial.mmult(temp2,temp);
          temp2.symmetrize();
          tempv1=0.0; Dmat.vmult(tempv1, vecform(temp2));
          temp3=0.0; matform(temp3,tempv1);

          CE_tau_trial.mmult(temp1,temp3);
          temp3=0.0; temp2.mmult(temp3,T_star_tau_trial);

          temp1.add(2.0,temp3);

          for(unsigned int k=0;k<dim;k++){
            for(unsigned int l=0;l<dim;l++){
              if(((resolved_shear_tau_trial(i)-W_kh_tau(i))*(resolved_shear_tau_trial(j) - W_kh_tau(j)))<0.0)
              A[i][j]-=SCHMID_TENSOR1(dim*i+k,l)*temp1[k][l];
              else
              A[i][j]+=SCHMID_TENSOR1(dim*i+k,l)*temp1[k][l];

            }
          }
          if ((resolved_shear_tau_trial(i) - W_kh_tau(i))<0.0)
          A[i][j] -= C_1[i]-C_2[i]*W_kh_tau(i);
          else
          A[i][j] += C_1[i] - C_2[i]*W_kh_tau(i);
        }
      }




      x_beta_old=0.0;

      unsigned int count1=0;

      Vector<double> b_PA(n_PA);

      for(unsigned int i=0;i<n_PA;i++){
        b_PA(i)=b(PA(i));
      }


      while((b_PA.linfty_norm())>tol1) {

        count1=count1+1;


        if(count1>this->userInputs.modelMaxSolverIterations)
        break;

        x_beta=0.0;



        //Modified slip system search for adding corrective term
        // [x_beta] = INACTIVE_SLIP_REMOVAL(A,b,PA,x_beta_old);
        inactive_slip_removal(active,x_beta_old,x_beta,n_PA,n_Tslip_systems,PA,b,A,A_PA);
        temp.reinit(dim,dim);
        del_FP.reinit(dim,dim);
        del_FP=0.0;
        for (unsigned int i=0;i<n_Tslip_systems;i++){
          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              temp[j][k]=SCHMID_TENSOR1[dim*i+j][k];
            }
          }


          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              if((resolved_shear_tau_trial(i) - W_kh_tau(i))>0)
              del_FP[j][k]=del_FP[j][k]+x_beta_old(i)*temp[j][k];
              else
              del_FP[j][k]=del_FP[j][k]-x_beta_old(i)*temp[j][k];
            }
          }

        }

        matrixExponential(del_FP).mmult(FP_tau,FP_t2);

        // % % % % % STEP 8 % % % % %
        temp.invert(FP_tau);
        temp.mmult(FpThetaInv,FthetaInv);
//        F_tau.mmult(FE_tau,temp);
        F_tau.mmult(FE_tau,FpThetaInv);

        FE_tau.Tmmult(Ce_tau,FE_tau);

        Ee_tau_trial=Ce_tau;
        temp=IdentityMatrix(dim);
        for(unsigned int i=0;i<dim;i++){
          for(unsigned int j=0;j<dim;j++){
            Ee_tau_trial[i][j] = 0.5*(Ee_tau_trial[i][j]-temp[i][j]);
          }
        }


        Dmat.vmult(tempv1, vecform(Ee_tau_trial));
        matform(T_star_tau,tempv1);


        resolved_shear_tau=0.0;

        Ce_tau.mmult(temp,T_star_tau);

        for(unsigned int i=0;i<n_Tslip_systems;i++){

          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              resolved_shear_tau(i)+=temp[j][k]*SCHMID_TENSOR1[dim*i+j][k];
            }
          }

          if (i > n_slip_systems - 1) {
            if ((resolved_shear_tau_trial(i)-W_kh_tau(i)) < 0)
            resolved_shear_tau(i) = W_kh_tau(i);
          }
        }


        // % % % % % STEP 9 % % % % %

        double h1=0;
        for(unsigned int i=0;i<n_Tslip_systems;i++){
          h1=0;
          for(unsigned int j=0;j<n_Tslip_systems;j++){
            h1=h1+h_alpha_beta_t(i,j)*x_beta(j);
          }
          s_alpha_tau(i)=s_alpha_tau(i)+h1;

        }

        for (unsigned int i = 0;i<n_slip_systems;i++) {//

          if (s_alpha_tau(i)>(saturationStress[i])) {
            s_alpha_tau(i) = saturationStress[i];
            ////abort();//

          }//

        }//

        for (unsigned int i = 0;i<n_twin_systems;i++) {//

          if (s_alpha_tau(n_slip_systems + i)>(saturationStressTwin[i])) {
            s_alpha_tau(n_slip_systems + i) = saturationStressTwin[i];

            //abort();
          }

        }

        for (unsigned int i = 0;i<n_Tslip_systems;i++) {
          if ((resolved_shear_tau_trial(i) - W_kh_tau(i))>0)
          W_kh_tau(i) = W_kh_tau(i) +(C_1[i] - C_2[i]*W_kh_tau(i))*(x_beta(i));
          else
          W_kh_tau(i) = W_kh_tau(i) +(-C_1[i] - C_2[i]*W_kh_tau(i))*(x_beta(i));
        }

        for(unsigned int i=0;i<n_Tslip_systems;i++){
          b(i)=fabs(resolved_shear_tau(i)- W_kh_tau(i))-s_alpha_tau(i);
        }

        b_PA.reinit(n_PA);

        for(unsigned int i=0;i<n_PA;i++){
          b_PA(i)=b(PA(i));
        }

      }

      for (unsigned int i=0;i<n_twin_systems;i++){
        twinfraction_iter[cellID][quadPtID][i]=twinfraction_conv[cellID][quadPtID][i]+x_beta_old[i+n_slip_systems]/twinShear;
      }

      for (unsigned int i=0;i<n_slip_systems;i++){
        slipfraction_iter[cellID][quadPtID][i]=slipfraction_conv[cellID][quadPtID][i]+x_beta_old[i];
      }

      Fpn_inv = 0.0; Fpn_inv.invert(FP_tau);
      Fpn_inv.mmult(FpThetaInv,FthetaInv);
      FE_tau = 0.0;
      //F_tau.mmult(FE_tau, Fpn_inv);
      F_tau.mmult(FE_tau, FpThetaInv);
      temp.reinit(dim,dim);
      det_FE_tau=FE_tau.determinant();
      FE_tau.mmult(temp,T_star_tau); temp.equ(1.0/det_FE_tau,temp);
      temp.mTmult(T_tau,FE_tau);

      det_F_tau=F_tau.determinant();
      temp.invert(F_tau); T_tau.mTmult(P_tau,temp);
      P_tau.equ(det_F_tau,P_tau);




      if (StiffnessCalFlag==1){


        delFp_delF_prev=delFp_delF;
        dels_delF_prev=dels_delF;


        delFe_delF=0.0;
        temp1.reinit(dim,dim);
        F_tau.mmult(temp1,Fpn_inv);

        for (unsigned int i=0;i<dim;i++){
          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              for (unsigned int l=0;l<dim;l++){
                for (unsigned int a=0;a<dim;a++){
                  for (unsigned int b=0;b<dim;b++){
                    //delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)-temp1(i,a)*delFp_delF(3*a+b,3*k+l)*Fpn_inv(b,j);
                    delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)-temp1(i,a)*delFp_delF(3*a+b,3*k+l)*FpThetaInv(b,j);
                  }
                }
                if(i==k){
                  //delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)+Fpn_inv(l,j);
                  delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)+FpThetaInv(l,j);
                }
              }
            }
          }
        }

        delEtrial_delF=0.0;
        for (unsigned int i=0;i<dim;i++){
          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              for (unsigned int l=0;l<dim;l++){
                for (unsigned int a=0;a<dim;a++){


                  delEtrial_delF(3*(i)+j,3*(k)+l)=delEtrial_delF(3*(i)+j,3*(k)+l)+0.5*(delFe_delF(3*(a)+i,3*(k)+l)*FE_tau(a,j)+delFe_delF(3*(a)+j,3*(k)+l)*FE_tau(a,i));
                }
              }
            }
          }
        }



        deltau_delF=0.0;
        temp.reinit(dim,dim);
        temp=0.0;
        temp.Tadd(-1.0,del_FP);
        temp1.reinit(dim,dim);
        temp1=matrixExponential(temp);


        temp1.reinit(dim,dim);
        temp=0.0;
        temp.add(-1.0,del_FP);
        temp2.reinit(dim,dim);
        temp2=matrixExponential(temp);
        TM.mmult(delT_delF,delEtrial_delF);

        for (unsigned int i=0;i<dim;i++){
          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              for (unsigned int l=0;l<dim;l++){
                for (unsigned int a=0;a<dim;a++){

                  deltau_delF(3*(i)+j,3*(k)+l)=deltau_delF(3*(i)+j,3*(k)+l)+ 2* delEtrial_delF(3*(i)+a,3*(k)+l)*T_star_tau(a,j)+Ce_tau(i,a)*delT_delF(3*(a)+j,3*(k)+l);

                }
              }
            }
          }
        }


        dels_delF=0.0;

        delh_beta_dels=0.0;

        // Hardening modulus
        for(unsigned int i=0;i<n_slip_systems;i++){
          delh_beta_dels(i)=initialHardeningModulus[i]*pow((1-s_alpha_tau(i)/saturationStress[i]),(powerLawExponent[i]-1))*(-1.0/saturationStress[i]);

        }
        for(unsigned int i=0;i<n_twin_systems;i++){
          delh_beta_dels(n_slip_systems+i)=initialHardeningModulusTwin[i]*pow((1-s_alpha_tau(n_slip_systems+i)/saturationStressTwin[i]),(powerLawExponentTwin[i]-1))*(-1.0/saturationStressTwin[i]);

        }

        FullMatrix<double> term_ds(n_Tslip_systems,n_Tslip_systems);
        term_ds=0.0;

        for(unsigned int k=0;k<n_Tslip_systems;k++){
          for(unsigned int l=0;l<n_Tslip_systems;l++){

            term_ds(k,l)=x_beta_old(l)*q(k,l)*delh_beta_dels(l);
          }
        }


        temp.reinit(n_Tslip_systems,n_Tslip_systems);
        temp=IdentityMatrix(n_Tslip_systems);
        temp.add(-1.0,term_ds);

        temp1.reinit(n_Tslip_systems,n_Tslip_systems);
        temp1.invert(temp);
        temp1.mmult(dels_delF,dels_delF_prev);

        delb_delF.reinit(n_PA,dim*dim);
        delb_delF=0.0;

        for(unsigned int k=0;k<n_PA;k++){
          tempv1.reinit(dim*dim);
          int itr=0;
          for(unsigned int i=0;i<dim;i++){
            for(unsigned int j=0;j<dim;j++){
              tempv1(itr)=SCHMID_TENSOR1(dim*PA(k)+i,j);
              itr=itr+1;
            }
          }

          tempv2.reinit(dim*dim);
          deltau_delF.Tvmult(tempv2,tempv1);
          if((resolved_shear_tau_trial(PA(k)) - W_kh_t(PA(k)))<0){
            tempv2.equ(-1.0,tempv2);
          }

          for(unsigned int l=0;l<(dim*dim);l++){

            delb_delF(k,l)=tempv2(l);
          }
        }


        double tol2=1.0;
        unsigned int count3=0;
        temp1.reinit(dim,dim);
        temp2.reinit(dim,dim);
        temp1=0.0;
        temp2=IdentityMatrix(dim);
        while(tol2>std::max(tol1/1e4,1e-12)){
          count3=count3+1;
          del_FP.mmult(temp1,temp2);
          temp1.equ((1.0/count3),temp1);
          tol2=temp1.frobenius_norm();
          temp2=temp1;
        }


        A2.reinit(n_PA,n_PA);
        A_ds=h_alpha_beta_t;

        for(unsigned int i=0;i<n_PA;i++){
          for(unsigned int j=0;j<n_PA;j++){
            A2(i,j)=h_alpha_beta_t(PA(i),PA(j));
          }
        }


        //Calculate the Stiffness Matrix A
        for(unsigned int j=0;j<n_PA;j++){
          temp.reinit(dim,dim); temp=0.0;

          for(unsigned int k=0;k<dim;k++){
            for(unsigned int l=0;l<dim;l++){
              temp[k][l]=SCHMID_TENSOR1(dim*PA(j)+k,l);
            }
          }

          diff_FP.reinit(dim,dim);
          diff_FP=temp;

          for(unsigned int k=1;k<=count3;k++){

            temp4=0.0;

            for(unsigned int l=0;l<=k;l++){

              temp1.reinit(dim,dim);
              temp2.reinit(dim,dim);
              temp3.reinit(dim,dim);
              temp1=IdentityMatrix(dim);
              temp2=IdentityMatrix(dim);

              for (unsigned int m=0;m<l;m++){
                temp3=temp1;
                temp3.mmult(temp1,del_FP);
              }

              for (unsigned int m=0;m<(k-l);m++){
                temp3=temp2;
                temp3.mmult(temp2,del_FP);
              }

              temp5=0.0;
              temp6=0.0;
              temp1.mmult(temp5,temp);
              temp5.mmult(temp6,temp2);
              temp4.add(1.0,temp6);

            }
            temp4.equ(pow(-1.0,k)/tgamma(k+2),temp4);
            diff_FP.add(1.0,temp4);
          }

          for(unsigned int i=0;i<n_PA;i++){

            temp5=del_FP;
            temp5.equ(-1.0,temp5);
            temp6.reinit(dim,dim); CE_tau_trial.mmult(temp6,matrixExponential(temp5));
            diff_FP.Tmmult(temp2,temp6);
            temp2.symmetrize();
            tempv1.reinit(2*dim);
            tempv1=0.0; Dmat.vmult(tempv1, vecform(temp2));
            temp3=0.0; matform(temp3,tempv1);

            Ce_tau.mmult(temp,temp3);
            temp3=0.0; temp2.mmult(temp3,T_star_tau);

            temp.add(2.0,temp3);


            for(unsigned int k=0;k<dim;k++){
              for(unsigned int l=0;l<dim;l++){
                if(((resolved_shear_tau_trial(PA(i))-W_kh_t(PA(i)))<0.0)^((resolved_shear_tau_trial(PA(j))- W_kh_t(PA(j)))<0.0))
                A2[i][j]-=SCHMID_TENSOR1(dim*PA(i)+k,l)*temp[k][l];
                else
                A2[i][j]+=SCHMID_TENSOR1(dim*PA(i)+k,l)*temp[k][l];

              }
            }
            if ((resolved_shear_tau_trial(PA(i)) - W_kh_t(PA(i)))<0.0)
            A2[i][j] -= C_1[PA(i)]-C_2[PA(i)]*W_kh_tau(PA(i));
            else
            A2[i][j] += C_1[PA(i)] - C_2[PA(i)]*W_kh_tau(PA(i));
          }
        }


        temp1.reinit(n_PA,n_PA);
        temp1.invert(A2);
        temp2.reinit(n_PA,dim*dim);

        for(unsigned int i=0;i<n_PA;i++){
          for(unsigned int j=0;j<dim*dim;j++){
            temp2[i][j]=delb_delF[i][j]-dels_delF[PA(i)][j];
          }
        }
        delgamma_delF.reinit(n_PA,dim*dim);
        temp1.mmult(delgamma_delF,temp2);

        delgamma_delF2=0.0;
        for(unsigned int i=0;i<n_PA;i++){
          for(unsigned int j=0;j<dim*dim;j++){
            delgamma_delF2[PA(i)][j]=delgamma_delF[i][j];
          }
        }




        S_PA.reinit(dim*dim,n_PA);

        for(unsigned int j=0;j<n_PA;j++){
          temp.reinit(dim,dim); temp=0.0;

          for(unsigned int k=0;k<dim;k++){
            for(unsigned int l=0;l<dim;l++){
              temp[k][l]=SCHMID_TENSOR1(dim*PA(j)+k,l);
            }
          }

          diff_FP.reinit(dim,dim);
          diff_FP=temp;

          for(unsigned int k=1;k<=count3;k++){

            temp4=0.0;

            for(unsigned int l=0;l<=k;l++){

              temp1.reinit(dim,dim);
              temp2.reinit(dim,dim);
              temp3.reinit(dim,dim);
              temp1=IdentityMatrix(dim);
              temp2=IdentityMatrix(dim);

              for (unsigned int m=0;m<l;m++){
                temp3=temp1;
                temp3.mmult(temp1,del_FP);
              }

              for (unsigned int m=0;m<(k-l);m++){
                temp3=temp2;
                temp3.mmult(temp2,del_FP);
              }

              temp5=0.0;
              temp6=0.0;
              temp1.mmult(temp5,temp);
              temp5.mmult(temp6,temp2);
              temp4.add(1.0,temp6);

            }
            temp4.equ(1/tgamma(k+2),temp4);
            diff_FP.add(1.0,temp4);
          }

          temp1.reinit(dim,dim);
          diff_FP.mmult(temp1,FP_t2);
          //tempv1.reinit(dim*dim);

          for(unsigned int k=0;k<dim;k++){
            for(unsigned int l=0;l<dim;l++){
              S_PA(3*k+l,j)=temp1(k,l);
              if((resolved_shear_tau_trial(PA(j))- W_kh_t(PA(j)))<0)
              S_PA(3*k+l,j)=-temp1(k,l);

            }
          }



        }


        S_PA.mmult(delFp_delF2,delgamma_delF);

        delFp_delF=0.0;
        temp1.reinit(dim,dim);
        temp1=matrixExponential(del_FP);

        for (unsigned int i=0;i<dim;i++){
          for (unsigned int j=0;j<dim;j++){
            for (unsigned int k=0;k<dim;k++){
              for (unsigned int l=0;l<dim;l++){
                for (unsigned int a=0;a<dim;a++){

                  delFp_delF(3*(i)+j,3*(k)+l)=delFp_delF(3*(i)+j,3*(k)+l)+temp1(i,a)*delFp_delF_prev(3*(a)+j,3*(k)+l);


                }
              }
            }
          }
        }


        delFp_delF.add(1.0,delFp_delF2);

        temp1.reinit(n_Tslip_systems,dim*dim);
        A_ds.mmult(temp1,delgamma_delF2);

        dels_delF_prev=dels_delF;
        dels_delF_prev.add(1.0,temp1);
      }

      iter1=iter1+1;

    }


    if (StiffnessCalFlag==1){
      delFe_delF=0.0;
      temp1.reinit(dim,dim);
      F_tau.mmult(temp1,Fpn_inv);

      for (unsigned int i=0;i<dim;i++){
        for (unsigned int j=0;j<dim;j++){
          for (unsigned int k=0;k<dim;k++){
            for (unsigned int l=0;l<dim;l++){
              for (unsigned int a=0;a<dim;a++){
                for (unsigned int b=0;b<dim;b++){
                  //delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)-temp1(i,a)*delFp_delF(3*a+b,3*k+l)*Fpn_inv(b,j);
                  delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)-temp1(i,a)*delFp_delF(3*a+b,3*k+l)*FpThetaInv(b,j);
                }
              }
              if(i==k){
//                delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)+Fpn_inv(l,j);
                delFe_delF(3*i+j,3*k+l)=delFe_delF(3*i+j,3*k+l)+FpThetaInv(l,j);
              }
            }
          }
        }
      }

      delTstar_delF=0.0;



      for (unsigned int i=0;i<dim;i++){
        for (unsigned int j=0;j<dim;j++){
          for (unsigned int k=0;k<dim;k++){
            for (unsigned int l=0;l<dim;l++){
              for (unsigned int a=0;a<dim;a++){
                for (unsigned int b=0;b<dim;b++){
                  for (unsigned int c=0;c<dim;c++){


                    delTstar_delF(3*(i)+j,3*(k)+l)=delTstar_delF(3*(i)+j,3*(k)+l)+ TM(3*(i)+j,3*(a)+b)*delFe_delF(3*(c)+a,3*(k)+l)*FE_tau(c,b);

                  }
                }
              }

            }
          }
        }
      }



      FullMatrix<double> PK_Stiff5(dim*dim,dim*dim);
      PK_Stiff5=0.0;
      temp4.reinit(dim,dim);
      temp4.invert(F_tau);
      temp.reinit(dim,dim);
      temp4.mmult(temp,FE_tau);
      temp1.reinit(dim,dim);
      T_star_tau.mTmult(temp1,temp);
      temp2.reinit(dim,dim);
      temp4.mmult(temp2,FE_tau); // Transpose the matrix
      temp3.reinit(dim,dim);
      FE_tau.mmult(temp3,T_star_tau);
      temp5.reinit(dim,dim);
      temp3.mTmult(temp5,F_tau);
      temp6=IdentityMatrix(dim);

      for (unsigned int i=0;i<dim;i++){
        for (unsigned int j=0;j<dim;j++){
          for (unsigned int k=0;k<dim;k++){
            for (unsigned int l=0;l<dim;l++){
              for (unsigned int a=0;a<dim;a++){
                for (unsigned int b=0;b<dim;b++){
                  PK_Stiff5(3*(i)+j,3*(k)+l)=PK_Stiff5(3*(i)+j,3*(k)+l)+ temp6(i,a)*delFe_delF(3*(a)+b,3*(k)+l)*temp1(b,j)+FE_tau(i,a)*delTstar_delF(3*(a)+b,3*(k)+l)*temp2(j,b)-temp3(i,a)*delFe_delF(3*(a)+b,3*(k)+l)*temp4(j,b);
                }
                PK_Stiff5(3*(i)+j,3*(k)+l)=PK_Stiff5(3*(i)+j,3*(k)+l)-temp5(i,a)*temp4(j,k)*temp4(l,a);
              }

            }
          }
        }
      }

      PK_Stiff5*=Jtheta;  // Check - temperature
      dP_dF=0.0;
      FullMatrix<double> L(dim,dim),mn(dim,dim);
      L = IdentityMatrix(dim);

      // Transform the tangent modulus back to crystal frame


      for(unsigned int m=0;m<dim;m++){
        for(unsigned int n=0;n<dim;n++){
          for(unsigned int o=0;o<dim;o++){
            for(unsigned int p=0;p<dim;p++){
              for(unsigned int i=0;i<dim;i++){
                for(unsigned int j=0;j<dim;j++){
                  for(unsigned int k=0;k<dim;k++){
                    for(unsigned int l=0;l<dim;l++){
                      dP_dF[m][n][o][p]=dP_dF[m][n][o][p]+PK_Stiff5(dim*i+j,dim*k+l)*L(i,m)*L(j,n)*L(k,o)*L(l,p);
                    }
                  }
                }
              }
            }
          }
        }
      }
    }

    P.reinit(dim,dim);
    P=P_tau;
    T=T_tau;


    sres_tau.reinit(n_Tslip_systems);
    sres_tau = s_alpha_tau;
    Wkh_tau.reinit(n_Tslip_systems);
    Wkh_tau = W_kh_tau;

    // Update the history variables
    Fe_iter[cellID][quadPtID]=FE_tau;
    Fp_iter[cellID][quadPtID]=FP_tau;

    for (unsigned int i = 0;i<n_Tslip_systems;i++) {
      s_alpha_iter[cellID][quadPtID][i]=sres_tau[i];
      W_kh_iter[cellID][quadPtID][i] = Wkh_tau[i];
    }


    ///////////////////////Reorientation due to twinning///////////////

    std::vector<double> local_twin;
    std::vector<double>::iterator result;
    double twin_pos, twin_max;
    Vector<double> quat1(4), rod(3), quat2(4), quatprod(4);

    if (enableTwinning){
      if (!this->userInputs.enableMultiphase){
        if (F_r > 0) {
          F_T = twinThresholdFraction + (twinSaturationFactor*F_e / F_r);
        }
        else {
          F_T = twinThresholdFraction;
        }
      }
      else{
        F_T = twinThresholdFraction;
      }

      //////Eq. (13) in International Journal of Plasticity 65 (2015) 61–84
      if (F_T > 1.0) {
        F_T = 1.0;
      }
      local_twin.resize(n_twin_systems,0.0);
      local_twin=twinfraction_iter[cellID][quadPtID];
      result = std::max_element(local_twin.begin(), local_twin.end());
      twin_pos= std::distance(local_twin.begin(), result);
      twin_max=local_twin[twin_pos];
      if (twin_conv[cellID][quadPtID] != 1.0) {
        if(F_r>0){
          if(twin_max > F_T){

            rod(0) = rot_conv[cellID][quadPtID][0];rod(1) = rot_conv[cellID][quadPtID][1];rod(2) = rot_conv[cellID][quadPtID][2];
            odfpoint(rotmat, rod);
            rod2quat(quat2, rod);
            quat1(0) = 0;
            quat1(1) = n_alpha[n_slip_systems + twin_pos][0];
            quat1(2) = n_alpha[n_slip_systems + twin_pos][1];
            quat1(3) = n_alpha[n_slip_systems + twin_pos][2];

            quatproduct(quatprod, quat2, quat1);


            quat2rod(quatprod, rod);

            odfpoint(rotmat, rod);

            rot_iter[cellID][quadPtID][0] = rod(0);rot_iter[cellID][quadPtID][1] = rod(1);rot_iter[cellID][quadPtID][2] = rod(2);
            rotnew_iter[cellID][quadPtID][0] = rod(0);rotnew_iter[cellID][quadPtID][1] = rod(1);rotnew_iter[cellID][quadPtID][2] = rod(2);
            twin_iter[cellID][quadPtID] = 1.0;
            for (unsigned int i = 0;i < n_twin_systems;i++) {
              s_alpha_iter[cellID][quadPtID][n_slip_systems + i] =100000;
            }
          }
        }
      }
    }


  }
 
//////////////////////////////////////////////////////////////////////////
// Thermal helper functions
//////////////////////////////////////////////////////////////////////////

template <int dim>
double crystalPlasticity<dim>::interpolationTemp(double t) const
{
  const std::vector<double> &times=this->userInputs.simTempTimes;
  const std::vector<double> &temps=this->userInputs.simTempVals;
  if (t<=times.front()) return temps.front();
  if (t>=times.back()) return temps.back();
  unsigned int m=1;
  while (times[m]<t) m++;
  double w=(t-times[m-1])/(times[m]-times[m-1]);
  return (1.0-w)*temps[m-1]+w*temps[m];
}

template <int dim>
double crystalPlasticity<dim>::interpolateMaterialTable(const std::vector<double> &values, double theta) const
{
  // Input validation guarantees materialTemps covers every schedule temperature, so the end clamps are never reached in a validated run
  const std::vector<double> &grid=this->userInputs.materialTemps;
  if (theta<=grid.front()) return values.front();
  if (theta>=grid.back()) return values.back();
  unsigned int m=1;
  while (grid[m]<theta) m++;
  double w=(theta-grid[m-1])/(grid[m]-grid[m-1]);
  return (1.0-w)*values[m-1]+w*values[m];
}

template <int dim>
double crystalPlasticity<dim>::integrateMaterialTable(const std::vector<double> &values, double theta) const
{
  // Exact integral of the piecewise-linear table from materialTemps.front() to theta (trapezoid per segment)
  const std::vector<double> &grid=this->userInputs.materialTemps;
  double integral=0.0;
  for (unsigned int m=1;m<grid.size();m++){
    if (theta<=grid[m-1]) break;
    double upper=std::min(theta,grid[m]);
    double valueUpper=values[m-1]+(values[m]-values[m-1])*(upper-grid[m-1])/(grid[m]-grid[m-1]);
    integral+=0.5*(values[m-1]+valueUpper)*(upper-grid[m-1]);
  }
  return integral;
}

template <int dim>
double crystalPlasticity<dim>::thermalStretch(unsigned int axis, double theta) const
{
  // Instantaneous (true) CTE along crystal axis 1-3: lambda = exp(int_{theta0}^{theta} alpha),
  // with theta0 = theta(t=0) = simTempVals[0], the stress-free temperature
  const std::vector<double> &alpha = (axis==0) ? this->userInputs.alpha1Vals
                                   : (axis==1) ? this->userInputs.alpha2Vals
                                               : this->userInputs.alpha3Vals;
  return std::exp(integrateMaterialTable(alpha,theta)-integrateMaterialTable(alpha,this->userInputs.simTempVals[0]));
}

template <int dim>
double crystalPlasticity<dim>::slipFamilyValue(unsigned int slipSystem, const std::vector<double> &bas,
  const std::vector<double> &pri, const std::vector<double> &pyr, double theta) const
{
  // Slip files list basal systems first, then prismatic, then pyramidal
  if (slipSystem<this->userInputs.numBasalSystems)
    return interpolateMaterialTable(bas,theta);
  if (slipSystem<this->userInputs.numBasalSystems+this->userInputs.numPrismaticSystems)
    return interpolateMaterialTable(pri,theta);
  return interpolateMaterialTable(pyr,theta);
}

template <int dim>
void crystalPlasticity<dim>::assembleThermalStiffness(double theta, FullMatrix<double> &C) const
{
  // Voigt order 11,22,33,23,13,12, engineering shear (same convention as Elastic Stiffness rows).
  // Trigonal (-3m) form with x along a; C66 is read, so the same form also covers hexagonal,
  // tetragonal (4/mmm) and cubic inputs.
  const double c11=interpolateMaterialTable(this->userInputs.c11Vals,theta);
  const double c12=interpolateMaterialTable(this->userInputs.c12Vals,theta);
  const double c13=interpolateMaterialTable(this->userInputs.c13Vals,theta);
  const double c14=interpolateMaterialTable(this->userInputs.c14Vals,theta);
  const double c33=interpolateMaterialTable(this->userInputs.c33Vals,theta);
  const double c44=interpolateMaterialTable(this->userInputs.c44Vals,theta);
  const double c66=interpolateMaterialTable(this->userInputs.c66Vals,theta);
  C.reinit(6,6); C=0.0;
  C[0][0]=c11; C[0][1]=c12; C[0][2]=c13; C[0][3]=c14;
  C[1][0]=c12; C[1][1]=c11; C[1][2]=c13; C[1][3]=-c14;
  C[2][0]=c13; C[2][1]=c13; C[2][2]=c33;
  C[3][0]=c14; C[3][1]=-c14; C[3][3]=c44;
  C[4][4]=c44; C[4][5]=c14;
  C[5][4]=c14; C[5][5]=c66;
}

template <int dim>
bool crystalPlasticity<dim>::isPositiveDefinite(const FullMatrix<double> &A) const
{
  // Cholesky factorization of the symmetric matrix A; it fails at the first non-positive pivot
  const unsigned int n=A.m();
  FullMatrix<double> L(n,n);
  for (unsigned int j=0;j<n;j++){
    double d=A(j,j);
    for (unsigned int k=0;k<j;k++) d-=L(j,k)*L(j,k);
    if (d<=0.0) return false;
    L(j,j)=std::sqrt(d);
    for (unsigned int i=j+1;i<n;i++){
      double s=A(i,j);
      for (unsigned int k=0;k<j;k++) s-=L(i,k)*L(j,k);
      L(i,j)=s/L(j,j);
    }
  }
  return true;
}

  #include "../../../include/crystalPlasticity_template_instantiations.h"
