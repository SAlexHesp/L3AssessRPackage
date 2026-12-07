#include <Rcpp.h>
using namespace Rcpp;


// [[Rcpp::export]]
NumericMatrix CalcExpCatchPropIntAgeGivenLength_cpp(const int nLenCl, const int nAgeCl,
                                                    NumericMatrix ExpRetCatchPropLengthGivenIntAge,
                                                    NumericVector ExpRetCatchPropAtIntAge) {


  //conditional age at length likelihood (based on mathematical description
  //given by Piner et al., 2015) - for age and length-based catch curve
  int i;
  int t;
  NumericVector FractDenom(nLenCl);
  NumericMatrix ExpRetCatchPropAgeGivenLength(nAgeCl, nLenCl);

  for (i=0; i<nLenCl; i++) {
    for (t=0; t<nAgeCl; t++) {
      FractDenom(i) = FractDenom(i) + (ExpRetCatchPropLengthGivenIntAge(t,i) * ExpRetCatchPropAtIntAge(t));
    } // t

    if (FractDenom(i) < 1E-20) {
      FractDenom(i) = 1E-20;
      //std::cout << "  i " << i << " FractDenom(i) " << FractDenom(i) << std::endl;
    }


    for (t=0; t<nAgeCl; t++) {
      ExpRetCatchPropAgeGivenLength(t,i) = (ExpRetCatchPropLengthGivenIntAge(t,i) * ExpRetCatchPropAtIntAge(t))
      / FractDenom(i);
    } // t
  } // i

  return(ExpRetCatchPropAgeGivenLength);

}

// [[Rcpp::export]]
double CalcNLLCondAgeAtLength_cpp(const int nLenCl, const int nAgeCl,
                                  NumericMatrix ObsCatchFreqAtLengthAndIntAge,
                                  NumericVector ExpRetCatchPropIntAgeGivenLength) {


  //conditional age at length likelihood (based on mathematical description
  //given by Piner et al., 2015) - for age and length-based catch curve
  int i;
  int t;
  double temp;
  double NLL;

  temp = 0.0;
  for (i=0; i<nLenCl; i++) {
    for (t=0; t<nAgeCl; t++) {
      if (ObsCatchFreqAtLengthAndIntAge(t,i) > 0) {
        temp = temp + (ObsCatchFreqAtLengthAndIntAge(t,i) * log(ExpRetCatchPropIntAgeGivenLength(t,i) + 1E-4));
        //std::cout << "  i " << i << " t " << t << " obs num " << ObsCatchFreqAtLengthAndIntAge(t,i) <<
        //  " Exp prop " << ExpRetCatchPropIntAgeGivenLength(t,i) << std::endl;
      }
    } // t
  } // i

  NLL = -temp;

  return(NLL);

}

// [[Rcpp::export]]
List CalcCatches_AgeAndLengthBasedCatchCurves_cpp(NumericVector params, const double NatMortVal,
                                                  NumericVector RecLenDist, const double InitRecNumber, const int MaxAge,
                                                  const double TimeStep, const int nTimeSteps, const int nLenCl, NumericVector midpt,
                                                  NumericVector RetAtLength, NumericVector SelAtLength, const double DiscMort,
                                                  NumericMatrix LTM) {

  int i;
  int ii;
  int t;
  double FishMort;
  NumericVector SelLandAtLength(nLenCl);
  NumericVector SelDiscAtLength(nLenCl);
  NumericVector FAtLen(nLenCl); // fishing mortality at length associated with landings and discards
  NumericVector FAtLenReten(nLenCl); // fishing mortality at length associated with all fish captures
  NumericVector FAtLenDisc(nLenCl); // fishing mortality at length associated with all fish captures
  NumericVector ZAtLen(nLenCl);
  NumericVector Fish_NPerRec(nLenCl);
  NumericVector DiscCatchAtLen(nLenCl); // total released catches at length
  NumericVector RetCatchAtLen(nLenCl); // total retained catches at length
  NumericVector TotCatchAtLen(nLenCl); // total (released + retained) catches at length

  NumericMatrix Fish_NPerRecAtDecAgeLen(nTimeSteps, nLenCl);
  NumericMatrix Fish_SurvPerRecAtDecAgeLen(nTimeSteps, nLenCl);
  NumericMatrix RetCatchAtDecAgeLen(nTimeSteps, nLenCl); // retained catches at age and length
  NumericMatrix DiscCatchAtDecAgeLen(nTimeSteps, nLenCl); // retained catches at age and length
  NumericMatrix TotCatchAtDecAgeLen(nTimeSteps, nLenCl); // total (released + retained) catches at age and length

  //inverse of logit transformation
  // for between 0 and 1
  //FishMort = 1/(1+exp(-params(0)));
  //for between 0 and 2
  FishMort = (2.0 * exp(params(0))) / (1 + exp(params(0)));

  // per recruit numbers surviving after natural mortality
  for (i=0; i<nLenCl; i++) {
    Fish_NPerRecAtDecAgeLen(0,i) = RecLenDist(i) * InitRecNumber;

    Fish_NPerRec(i) = Fish_NPerRec(i) + Fish_NPerRecAtDecAgeLen(0,i);

    // selectivity of landings
    SelLandAtLength(i) = SelAtLength(i) * RetAtLength(i);

    // selectivity of discards
    SelDiscAtLength(i) = SelAtLength(i) * (1.0 - RetAtLength(i));

    // fishing mortality at length (allowing for both retention, and discarding)
    FAtLen(i) = (SelLandAtLength(i) + (DiscMort * SelDiscAtLength(i))) * FishMort;

    // total mortality at length
    ZAtLen(i) = NatMortVal + FAtLen(i);

    // fishing mortality used to calculate numbers of fish caught and retained
    FAtLenReten(i) = SelLandAtLength(i) * FishMort;

    // fishing mortality used to calculated numbers of fish discarded
    FAtLenDisc(i) = SelDiscAtLength(i) * FishMort;

    // calculate retained catch at length (in numbers)
    RetCatchAtDecAgeLen(0,i) = Fish_NPerRecAtDecAgeLen(0,i) * (FAtLenReten(i) / ZAtLen(i)) *
                                 (1 - exp(-ZAtLen(i)*TimeStep));
    RetCatchAtLen(i) = RetCatchAtLen(i) + RetCatchAtDecAgeLen(0,i);

    // calculate discarded catch at length  (in numbers)
    DiscCatchAtDecAgeLen(0,i) = Fish_NPerRecAtDecAgeLen(0,i) * (FAtLenDisc(i) / ZAtLen(i)) *
                                 (1 - exp(-ZAtLen(i)*TimeStep));
    DiscCatchAtLen(i) = DiscCatchAtLen(i) + DiscCatchAtDecAgeLen(0,i);

    // approximate total catches (caught + released)  (in numbers)
    //TotCatchAtDecAgeLen(0,i) = Fish_NPerRecAtDecAgeLen(0,i) * (FAtLenCapt(i) / ZAtLen(i)) *
    //                               (1 - exp(-ZAtLen(i)*TimeStep));
    TotCatchAtDecAgeLen(0,i) = RetCatchAtDecAgeLen(0,i) + DiscCatchAtDecAgeLen(0,i);

    TotCatchAtLen(i) = TotCatchAtLen(i) + TotCatchAtDecAgeLen(0,i);
    //std::cout << " i " << i << " RecLenDist " << RecLenDist(i) <<
    //  " SelAtLength " << SelAtLength(i) <<" FAtLen " << FAtLen(i) << std::endl;
  }

  // apply mortality to calculate survival
  for (t=1; t<nTimeSteps; t++) {

    for (i=0; i<nLenCl; i++) {
      if (t < nTimeSteps-1) {
        Fish_SurvPerRecAtDecAgeLen(t,i) = Fish_NPerRecAtDecAgeLen(t-1,i) * exp(-ZAtLen(i)*TimeStep);
      } // end if
      if (t == nTimeSteps-1) {
        Fish_SurvPerRecAtDecAgeLen(t,i) = Fish_NPerRecAtDecAgeLen(t-1,i) * exp(-ZAtLen(i)*TimeStep);
        // (1 - exp(-ZAtLen(i)));
      } // end if
      //std::cout << " t " << t << " i " << i << " Fish_SurvPerRecAtDecAgeLen " << Fish_SurvPerRecAtDecAgeLen(t,i) << std::endl;
    } // i


    // grow fish
    for (ii=0; ii<nLenCl; ii++) {  // starting length class
      for (i=0; i<nLenCl; i++) { // ending length class
        Fish_NPerRecAtDecAgeLen(t,i) = Fish_NPerRecAtDecAgeLen(t,i) + (Fish_SurvPerRecAtDecAgeLen(t,ii) * LTM(i,ii));
      } // i
    } // ii

    for (i=0; i<nLenCl; i++) {
      // add numbers per recruit at length, over timesteps to get marginal length distribution
      Fish_NPerRec(i) = Fish_NPerRec(i) + Fish_NPerRecAtDecAgeLen(t,i);

      // calculate catch at length for timestep (in numbers)
      RetCatchAtDecAgeLen(t,i) = Fish_NPerRecAtDecAgeLen(t,i) * (FAtLenReten(i) / ZAtLen(i)) *
                                   (1 - exp(-ZAtLen(i)*TimeStep));
      RetCatchAtLen(i) = RetCatchAtLen(i) + RetCatchAtDecAgeLen(t,i);

      // calculate discarded catch at length  (in numbers)
      DiscCatchAtDecAgeLen(t,i) = Fish_NPerRecAtDecAgeLen(t,i) * (FAtLenDisc(i) / ZAtLen(i)) *
                                  (1 - exp(-ZAtLen(i)*TimeStep));
      DiscCatchAtLen(i) = DiscCatchAtLen(i) + DiscCatchAtDecAgeLen(t,i);

      // total catches (caught + released)
      TotCatchAtDecAgeLen(t,i) = RetCatchAtDecAgeLen(t,i) + DiscCatchAtDecAgeLen(t,i);
      TotCatchAtLen(i) = TotCatchAtLen(i) + TotCatchAtDecAgeLen(t,i);
    } // i
  } // t

  return List::create(Named("SelLandAtLength") = SelLandAtLength,
                      Named("SelDiscAtLength") = SelDiscAtLength,
                      Named("Fish_NPerRecAtDecAgeLen") = Fish_NPerRecAtDecAgeLen,
                      Named("RetCatchAtDecAgeLen") = RetCatchAtDecAgeLen,
                      Named("DiscCatchAtDecAgeLen") = DiscCatchAtDecAgeLen,
                      Named("TotCatchAtDecAgeLen") = TotCatchAtDecAgeLen,
                      Named("RetCatchAtLen") = RetCatchAtLen,
                      Named("DiscCatchAtLen") = DiscCatchAtLen,
                      Named("TotCatchAtLen") = TotCatchAtLen,
                      Named("Fish_NPerRec") = Fish_NPerRec,
                      Named("FAtLen") = FAtLen,
                      Named("ZAtLen") = ZAtLen,
                      Named("FAtLenReten") = FAtLenReten,
                      Named("FAtLenDisc") = FAtLenDisc);

} // end function

// [[Rcpp::export]]
NumericMatrix CalcLTM_cpp(NumericVector TimeStepGrowthSizeInc, const double CVSizeAtAge,
                                  NumericVector lbnd, NumericVector midpt, NumericVector ubnd,
                                  const int nLenCl) {

  // set up data frame for length-transition matrix
  int i;
  int ii;
  NumericMatrix LTM(nLenCl, nLenCl);
  NumericVector MeanEndingLength(nLenCl);
  NumericVector StDev(nLenCl);
  NumericVector temp;
  double colsum;

    MeanEndingLength = midpt + TimeStepGrowthSizeInc;
    StDev = MeanEndingLength * CVSizeAtAge;

      for (ii=0; ii<nLenCl; ii++) { // starting length class, upper bound - lower bound

        temp = pnorm(ubnd, MeanEndingLength(ii), StDev(ii)) -
          pnorm(lbnd, MeanEndingLength(ii), StDev(ii));

        // ensure columns sum to zero
        colsum = sum(temp);
        if (colsum > 0.0) {
          temp = temp / colsum;
        }
        
        for (i=0; i<nLenCl; i++) {
          LTM(i,ii) = temp(i);
        }
      }

      return LTM;
}

// [[Rcpp::export]]
List UpdateGrowthAndSurvival_cpp(const int ReprodPattern, const double TimeStep, const int nAgeSteps, const int nLenCl,
                                 const double InitRatioFem, NumericMatrix RecLenDist, const double NatMort, NumericVector FemZAtLen,
                                 NumericVector MalZAtLen, NumericVector PropFemAtLen, NumericMatrix LTM_Fem,
                                 NumericMatrix LTM_Mal, NumericVector FemWtAtLen, NumericVector MalWtAtLen, const double ReprodScale,
                                 NumericVector FemPropMatAtLen, NumericVector MalPropMatAtLen) {

  int t;
  int i;
  int ii;
  NumericMatrix Unfish_FemNPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Fish_FemNPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Unfish_MalNPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Fish_MalNPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Unfish_FemSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Fish_FemSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Unfish_MalSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Fish_MalSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix tempUnfish_FemSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix tempFish_FemSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix tempUnfish_MalSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix tempFish_MalSurvPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Unfish_FemSpBiomPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Fish_FemSpBiomPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Unfish_MalSpBiomPerRecAtAge(nAgeSteps,nLenCl);
  NumericMatrix Fish_MalSpBiomPerRecAtAge(nAgeSteps,nLenCl);

  NumericVector Unfish_FemNPerRec(nLenCl);
  NumericVector Fish_FemNPerRec(nLenCl);
  NumericVector Unfish_MalNPerRec(nLenCl);
  NumericVector Fish_MalNPerRec(nLenCl);
  NumericVector Unfish_FemSpBiomAtAge(nAgeSteps);
  NumericVector Fish_FemSpBiomAtAge(nAgeSteps);
  NumericVector Unfish_MalSpBiomAtAge(nAgeSteps);
  NumericVector Fish_MalSpBiomAtAge(nAgeSteps);

  NumericVector tempVec1(nLenCl);
  NumericVector tempVec2(nLenCl);
  NumericVector tempVec3(nLenCl);
  NumericVector tempVec4(nLenCl);

  double tempWt;

  for (t=0; t<nAgeSteps; t++) {
    if(t==0) {
      for (i=0; i<nLenCl; i++) {
        Unfish_FemNPerRecAtAge(t,i) = RecLenDist(0,i) * InitRatioFem;
        Fish_FemNPerRecAtAge(t,i) = Unfish_FemNPerRecAtAge(t,i);
        Unfish_FemNPerRec(i) = Unfish_FemNPerRec(i) + Unfish_FemNPerRecAtAge(t,i);
        Fish_FemNPerRec(i) = Fish_FemNPerRec(i) + Fish_FemNPerRecAtAge(t,i);

        Unfish_MalNPerRecAtAge(t,i) = RecLenDist(1,i) * (1.0 - InitRatioFem);
        Fish_MalNPerRecAtAge(t,i) = Unfish_MalNPerRecAtAge(t,i);
        Unfish_MalNPerRec(i) = Unfish_MalNPerRec(i) + Unfish_MalNPerRecAtAge(t,i);
        Fish_MalNPerRec(i) = Fish_MalNPerRec(i) + Fish_MalNPerRecAtAge(t,i);
      } // i
    } else { // t>0

      // calculate survival
      if (t < nAgeSteps-1) {
        for (i=0; i<nLenCl; i++) {
          // females
          Unfish_FemSurvPerRecAtAge(t,i) = Unfish_FemNPerRecAtAge(t-1,i) * exp(-NatMort*TimeStep);
          Fish_FemSurvPerRecAtAge(t,i) = Fish_FemNPerRecAtAge(t-1,i) * exp(-FemZAtLen(i)*TimeStep);

          // males
          Unfish_MalSurvPerRecAtAge(t,i) = Unfish_MalNPerRecAtAge(t-1,i) * exp(-NatMort*TimeStep);
          Fish_MalSurvPerRecAtAge(t,i) = Fish_MalNPerRecAtAge(t-1,i) * exp(-MalZAtLen(i)*TimeStep);
        }
      }
      if (t == nAgeSteps-1) {
        for (i=0; i<nLenCl; i++) {
          // females
          Unfish_FemSurvPerRecAtAge(t,i) = Unfish_FemNPerRecAtAge(t-1,i) * exp(-NatMort*TimeStep) / (1 - exp(-NatMort*TimeStep));
          Fish_FemSurvPerRecAtAge(t,i) = Fish_FemNPerRecAtAge(t-1,i) * exp(-FemZAtLen(i)*TimeStep) / (1 - exp(-FemZAtLen(i)*TimeStep));
          // males
          Unfish_MalSurvPerRecAtAge(t,i) = Unfish_MalNPerRecAtAge(t-1,i) * exp(-NatMort*TimeStep) / (1 - exp(-NatMort*TimeStep));
          Fish_MalSurvPerRecAtAge(t,i) = Fish_MalNPerRecAtAge(t-1,i) * exp(-MalZAtLen(i)*TimeStep) / (1 - exp(-MalZAtLen(i)*TimeStep));
        }
      }

      if (ReprodPattern > 1) { // hermaphroditic species
        // assuming that, regardless of fishing pattern, the sex ratio at age is determined by
        // by the logistic curve describing probability of sex change at age
        for (i=0; i<nLenCl; i++) {
          tempUnfish_FemSurvPerRecAtAge(t,i) = PropFemAtLen(i) * (Unfish_FemSurvPerRecAtAge(t,i) + Unfish_MalSurvPerRecAtAge(t,i));
          tempUnfish_MalSurvPerRecAtAge(t,i) = (1 - PropFemAtLen(i)) * (Unfish_FemSurvPerRecAtAge(t,i) + Unfish_MalSurvPerRecAtAge(t,i));
          Unfish_FemSurvPerRecAtAge(t,i) = tempUnfish_FemSurvPerRecAtAge(t,i);
          Unfish_MalSurvPerRecAtAge(t,i) = tempUnfish_MalSurvPerRecAtAge(t,i);

          tempFish_FemSurvPerRecAtAge(t,i) = PropFemAtLen(i) * (Fish_FemSurvPerRecAtAge(t,i) + Fish_MalSurvPerRecAtAge(t,i));
          tempFish_MalSurvPerRecAtAge(t,i) = (1 - PropFemAtLen(i)) * (Fish_FemSurvPerRecAtAge(t,i) + Fish_MalSurvPerRecAtAge(t,i));
          Fish_FemSurvPerRecAtAge(t,i) = tempFish_FemSurvPerRecAtAge(t,i);
          Fish_MalSurvPerRecAtAge(t,i) = tempFish_MalSurvPerRecAtAge(t,i);
        } // i
      } // reproductive pattern

      // grow fish
      for (ii=0; ii<nLenCl; ii++) {  // starting length class
        for (i=0; i<nLenCl; i++) { // ending length class
          tempVec1(i) = tempVec1(i) + (Unfish_FemSurvPerRecAtAge(t,ii) * LTM_Fem(i,ii));
          tempVec2(i) = tempVec2(i) + (Unfish_MalSurvPerRecAtAge(t,ii) * LTM_Mal(i,ii));
          tempVec3(i) = tempVec3(i) + (Fish_FemSurvPerRecAtAge(t,ii) * LTM_Fem(i,ii));
          tempVec4(i) = tempVec4(i) + (Fish_MalSurvPerRecAtAge(t,ii) * LTM_Mal(i,ii));
        } // i
      } // ii

      for (i=0; i<nLenCl; i++) {
        Unfish_FemNPerRecAtAge(t,i) = tempVec1(i);
        Unfish_MalNPerRecAtAge(t,i) = tempVec2(i);
        Fish_FemNPerRecAtAge(t,i) = tempVec3(i);
        Fish_MalNPerRecAtAge(t,i) = tempVec4(i);
        tempVec1(i)=0;
        tempVec2(i)=0;
        tempVec3(i)=0;
        tempVec4(i)=0;
        Unfish_FemNPerRec(i) = Unfish_FemNPerRec(i) + Unfish_FemNPerRecAtAge(t,i);
        Unfish_MalNPerRec(i) = Unfish_MalNPerRec(i) + Unfish_MalNPerRecAtAge(t,i);
        Fish_FemNPerRec(i) = Fish_FemNPerRec(i) + Fish_FemNPerRecAtAge(t,i);
        Fish_MalNPerRec(i) = Fish_MalNPerRec(i) + Fish_MalNPerRecAtAge(t,i);
      }
    } // else
  } // t

  // calculate unfished mature biomass at age
  for (t=0; t<nAgeSteps; t++) {
    for (i=0; i<nLenCl; i++) {
      tempWt = FemWtAtLen(i) * 1000;
      Unfish_FemSpBiomPerRecAtAge(t,i) = Unfish_FemNPerRecAtAge(t,i) * (pow(tempWt,ReprodScale) / 1000) * FemPropMatAtLen(i);
      Fish_FemSpBiomPerRecAtAge(t,i) = Fish_FemNPerRecAtAge(t,i) * (pow(tempWt,ReprodScale) / 1000) * FemPropMatAtLen(i);
      tempWt = MalWtAtLen(i) * 1000;
      Unfish_MalSpBiomPerRecAtAge(t,i) = Unfish_MalNPerRecAtAge(t,i) * (pow(tempWt,ReprodScale) / 1000) * MalPropMatAtLen(i);
      Fish_MalSpBiomPerRecAtAge(t,i) = Fish_MalNPerRecAtAge(t,i) * (pow(tempWt,ReprodScale) / 1000) * MalPropMatAtLen(i);

      Unfish_FemSpBiomAtAge(t) = Unfish_FemSpBiomAtAge(t) + Unfish_FemSpBiomPerRecAtAge(t,i);
      Fish_FemSpBiomAtAge(t) = Fish_FemSpBiomAtAge(t) + Fish_FemSpBiomPerRecAtAge(t,i);
      Unfish_MalSpBiomAtAge(t) = Unfish_MalSpBiomAtAge(t) + Unfish_MalSpBiomPerRecAtAge(t,i);
      Fish_MalSpBiomAtAge(t) = Fish_MalSpBiomAtAge(t) + Fish_MalSpBiomPerRecAtAge(t,i);
    }
  } // t

  return List::create(Named("Unfish_FemNPerRecAtAge") = Unfish_FemNPerRecAtAge,
                      Named("Fish_FemNPerRecAtAge") = Fish_FemNPerRecAtAge,
                      Named("Unfish_MalNPerRecAtAge") = Unfish_MalNPerRecAtAge,
                      Named("Fish_MalNPerRecAtAge") = Fish_MalNPerRecAtAge,
                      Named("Unfish_FemNPerRec") = Unfish_FemNPerRec,
                      Named("Fish_FemNPerRec") = Fish_FemNPerRec,
                      Named("Unfish_MalNPerRec") = Unfish_MalNPerRec,
                      Named("Fish_MalNPerRec") = Fish_MalNPerRec,
                      Named("Unfish_FemSpBiomPerRecAtAge") = Unfish_FemSpBiomPerRecAtAge,
                      Named("Fish_FemSpBiomPerRecAtAge") = Fish_FemSpBiomPerRecAtAge,
                      Named("Unfish_MalSpBiomPerRecAtAge") = Unfish_MalSpBiomPerRecAtAge,
                      Named("Fish_MalSpBiomPerRecAtAge") = Fish_MalSpBiomPerRecAtAge,
                      Named("Unfish_FemSpBiomAtAge") = Unfish_FemSpBiomAtAge,
                      Named("Fish_FemSpBiomAtAge") = Fish_FemSpBiomAtAge,
                      Named("Unfish_MalSpBiomAtAge") = Unfish_MalSpBiomAtAge,
                      Named("Fish_MalSpBiomAtAge") = Fish_MalSpBiomAtAge);
}
