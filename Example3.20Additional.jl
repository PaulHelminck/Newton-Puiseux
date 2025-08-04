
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


C=InitialTropicalization(C);
red=ReductionMap(R3,0);
g=red(f);
S=FactorDomain(R3,J,g);
S2=FilterFactor(R3,S);
C=RetrieveNewPolynomialsEtale(S2,C,1);

f=C[1][1];
TropicalRoots(R3,f,3)

f=ValuationScaling(R3,f,1,3);
g=red(f);
S=FactorDomain(R3,J,g);
S2=FilterFactor(R3,S);
S2
