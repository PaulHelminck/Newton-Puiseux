

###The code below requires "FactorDomain.jl" and "Code1.jl" to be included. 
###This can be done using include("/localdir/FactorDomain.jl"), where /localdir is the local directory. 

###Example 3.15 in the paper "A monogenic algorithm for calculating dual intersection graphs of semistable models". 
###
###We first calculate the expansions with respect to x2. In the first initialization step, we added an explanation of all the 
###different variables. Later on, we will omit these. 

#####
#####
###We initialize as follows. 
#####
#####
K = QQ;
R3, (z,x1,x2) = polynomial_ring(K, ["z","x1", "x2"]);
##The number of coefficient variables
c1=0;
##The number of parameters. 
c2=2;
##The set of approximations.
V=[];
##The global approximation height. 
r=0;
##The set of relations in the coefficient algebra. 
AlgPols=[];
push!(AlgPols,zero(R3))
J=ideal(R3,AlgPols);
##The current state of the algorithm. There are two states: "etale" or "tropical". We start with etale. 
state="etale";
##We define the data as in Example 3.14. 
t=x1*x2;
x=x1^4;
f = (t^2 + 1)*z^4 +
    (t^4*x + t^4)*z^3 +
    (t^10*x^2 + (t^12 - 2)*x + t^10)*z^2 +
    (t^14*x^3 + t^16*x^2 + t^16*x + t^14)*z +
    (t^22*x^4 + t^8*x^3 + (1 + t^6)*x^2 + t^8*x + t^22);
##We collect the initial data. 
C=[];
w=[f,R3,AlgPols,c1,c2,r,V,state];
push!(C,w);
#####
#####
###This finishes the initialization process. 
#####
#####

##To start the algorithm, we first find the different tropical roots of f. For each root, we scale f and obtain a new polynomial. 
##In this case, only 0 is a tropical root, so the data does not change. 
C=InitialTropicalization(C);

##
## We now run the algorithm with respect to the first root until height 5.
C=IterationNP(C,1,5);
##C[1][3] gives the polynomial 4*w1^2 + x1^6, which gives a finite field extension. 
## Note that this polynomial splits over Q\subset Q(i), where i^2+1. 
##
##C[1][7] gives 
# Any[QQMPolyRingElem[x1^2 1], 0]
# Any[Any[w1, 1], 1]
# Any[QQMPolyRingElem[-3//8*x1^4 1], 2]
# Any[QQMPolyRingElem[-x1^10 + 5//4*x1^8 - x1^6 8*w1], 3]
# Any[QQMPolyRingElem[-1//4*x1^8 + 35//128*x1^6 - 1//4*x1^4 1], 4]
##In other words, the power series expansion is x2^(0)*x1^2+x2*(w1)+x2^2*(-3//8*x1^4)+x2^3*(-x1^10 + 5//4*x1^8 - x1^6)/(8*w1)
C=IterationNP(C,2,5);
##C[2][7] gives 
 #Any[QQMPolyRingElem[-x1^2 1], 0]
 #Any[Any[w1, 1], 1]
 #Any[QQMPolyRingElem[3//8*x1^4 1], 2]
 #Any[QQMPolyRingElem[x1^10 + 5//4*x1^8 + x1^6 8*w1], 3]
 #Any[QQMPolyRingElem[-1//4*x1^8 - 35//128*x1^6 - 1//4*x1^4 1], 4]
 #Here 4*w1^2 + x1^6 as before.  


## To calculate the m-adic power series expansions, we need to know the x1-adic power series expansions of 4w1^2+x1^6.
## The approximations are obvious in this case, but we apply the algorithm to see what it gives us. 

R2,(z,x1)=polynomial_ring(K, ["z","x1"]);
c1=0;
c2=1;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R2))
J=ideal(R2,AlgPols)
state="etale";
f=4*z^2+x1^6;
C=[];
ww=[f,R2,AlgPols,c1,c2,r,V,state];
push!(C,ww);
C=InitialTropicalization(C);
C=IterationNP(C,1,5);
C[1][7]
###Output is Any[Any[w1, 1], 3], where 4*w1^2+1=0. The power series expansions of 4*z^2+x1^6 are thus w1*x1^3. 
##Note that C[1][6] is infinity, so that this is an exact approximation. 
###
###


 




###Example 3.15.
###
###We now calculate the expansions with respect to x1.


#####
#####
###We initialize as follows. 
#####
#####
K = QQ;
R3, (z,x2,x1) = polynomial_ring(K, ["z","x2", "x1"]);
##The number of coefficient variables
c1=0;
c2=2;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R3))
J=ideal(R3,AlgPols)
state="etale";
t=x1*x2;
x=x1^4;
f = (t^2 + 1)*z^4 +
    (t^4*x + t^4)*z^3 +
    (t^10*x^2 + (t^12 - 2)*x + t^10)*z^2 +
    (t^14*x^3 + t^16*x^2 + t^16*x + t^14)*z +
    (t^22*x^4 + t^8*x^3 + (1 + t^6)*x^2 + t^8*x + t^22);
C=[];
w1=[f,R3,AlgPols,c1,c2,r,V,state];
push!(C,w1);
#####
#####
###This finishes the initialization process. 
#####
#####


###We first calculate the initial tropical data.  
C=InitialTropicalization(C);
###Note that this changes the data now: the roots all have valuation 2, and in the scaled version (which is C[1][1]) they have valuation 0. 
C=IterationNP(C,1,5);
#The element C[1][7] gives 
#Any[QQMPolyRingElem[1 1], 2]
# Any[Any[w1, 1], 3]
#Any[QQMPolyRingElem[-1//4*x2^4 - 3//8*x2^2 1], 4]
#Here 4*w1^2 + x2^4 + x2^2=0. This relation can be found in C[1][3].
#In terms of power series, we then have alpha=x1^2+w1x1^(3)+(-1//4*x2^4 - 3//8*x2^2)x1^(4).
C=IterationNP(C,2,5);
#The element C[2][7] gives
# Any[QQMPolyRingElem[-1 1], 2]
# Any[Any[w1, 1], 3]
# Any[QQMPolyRingElem[-1//4*x2^4 + 3//8*x2^2 1]
# Here -4*w1^2 + x2^4 - x2^2=0. This relation can be found in C[2][3].  
#In terms of power series, this is alpha=-x1^2+w1(x1)^(3)+(-1//4*x2^4 + 3//8*x2^2)x1^(4). 
###Since length(C)=2, this concludes the calculation. 

## We now calculate the x2-adic power series expansions of 4*w1^2 + x2^4 + x2^2 and -4*w1^2 + x2^4 - x2^2. This then gives the m-adic power series expansions of the
## roots of f. 
R2,(z,x2)=polynomial_ring(K, ["z","x2"]);
c1=0;
c2=1;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R2))
J=ideal(R2,AlgPols)
state="etale";
f=4*z^2+x2^4+x2^2;
C=[];
ww=[f,R2,AlgPols,c1,c2,r,V,state];
push!(C,ww);
C=InitialTropicalization(C);
C=IterationNP(C,1,5);
#C=IterationNP(C,1,10);
### The element C[1][7] gives 
#=  Any[Any[w1, 1], 1]
 Any[QQMPolyRingElem[-1 8*w1], 3]
 =#
 ### Here 4*w1^2 + 1=0 as before. The power series expansions are thus alpha=w1*x2+(-1/(8*w1))*x2^3.  

 ### We now calculate the ones for -4*w1^2 + x2^4 - x2^2.
R2,(z,x2)=polynomial_ring(K, ["z","x2"]);
c1=0;
c2=1;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R2))
J=ideal(R2,AlgPols)
state="etale";
f=-4*z^2+x2^4-x2^2;
C=[];
ww=[f,R2,AlgPols,c1,c2,r,V,state];
push!(C,ww);
C=InitialTropicalization(C);
C=IterationNP(C,1,5);
#C=IterationNP(C,1,20);
C[1][7]
### The answer is similar:  
#Any[Any[w1, 1], 1]
# Any[QQMPolyRingElem[-1 -8*w1], 3]
# Here  4*w1^2 + 1=0. 
### The power series expansions are alpha=w1*x2+(1/(8*w1))*x2^3. 






