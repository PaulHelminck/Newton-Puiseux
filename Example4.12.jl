

###The code below requires "FactorDomain.jl" and "Code1.jl" to be included. 
###This can be done using include("/localdir/FactorDomain.jl"), where /localdir is the local directory. 

###Example 4.12 in the paper "A monogenic algorithm for calculating dual intersection graphs of semistable models".
###
###In the algorithm, we will take our field to be Q(t) rather than Qp(p^{1/2}) for p large. The results will be the same. 
### We use the notation from the paper. We will first calculate the expansions with respect to v. 


###Initialization
K = QQ;
R3, (z,u,v) = polynomial_ring(K, ["z","u", "v"]);
t=u*v;
x=u*t;
c1=0;
c2=2;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R3))
J=ideal(R3,AlgPols)
state="etale";
f=-x*z^3 - 2*x*z^2 + (x^3 - x + t^2)*z + t^2;
C=[];
w=[f,R3,AlgPols,c1,c2,r,V,state];
push!(C,w);
###We now calculate the initial tropical data. 
C=InitialTropicalization(C);
###Note that this gives two polynomials for the 2 different valuations. 
### We first calculate the expansions of the first polynomial up to height 5. 
C=IterationNP(C,1,5);
C[1][7]
#= Any[QQMPolyRingElem[-1 1], 0]
  Any[Any[w1, 1], 1]
 Any[QQMPolyRingElem[w1 - u^4 2*w1 + 1], 2]
 Any[QQMPolyRingElem[18*w1*u^8 + 13*w1*u^4 + 2*w1 - 8*u^12 - 11*u^8 - 2*u^4 16*u^8 + 8*u^4 + 1], 3]
 Any[QQMPolyRingElem[-32768*w1*u^36 - 266240*w1*u^32 - 496640*w1*u^28 - 444416*w1*u^24 - 231680*w1*u^20 - 75792*w1*u^16 - 15860*w1*u^12 - 2070*w1*u^8 - 154*w1*u^4 - 5*w1 + 114688*u^36 + 292864*u^32 + 308736*u^28 + 179200*u^24 + 63360*u^20 + 14072*u^16 + 1926*u^12 + 149*u^8 + 5*u^4 65536*u^32 + 131072*u^28 + 114688*u^24 + 57344*u^20 + 17920*u^16 + 3584*u^12 + 448*u^8 + 32*u^4 + 1], 4]
 =#
 ###Here -w1^2 - w1 + u^4=0. The power series expansions of these roots are thus alpha=-1+w1*v+(w1 - u^4)/(2*w1+1)v^2+...
 ###We now calculate the power series expansions of the remaining root up to height 5. 
 C=IterationNP(C,2,5);
 C[2][7]
 #= Any[QQMPolyRingElem[1 1], 1]
 Any[QQMPolyRingElem[-1 1], 2]
 Any[QQMPolyRingElem[u^4 + 2 1], 3]
 Any[QQMPolyRingElem[-4*u^4 - 5 1], 4]
 =#
 ### There is field extension required here. The root is thus alpha=1*v-v^2+(u^4+2)v^3+(-4u^4-5)v^4+...
 
 ##We now calculate the u-adic expansions of -w1^2 - w1 + u^4=0. 
 R2,(z,u)=polynomial_ring(K, ["z","u"]);
c1=0;
c2=1;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R2))
J=ideal(R2,AlgPols)
state="etale";
f=-1*z^2-z+u^4;
C=[];
ww=[f,R2,AlgPols,c1,c2,r,V,state];
push!(C,ww);
C=InitialTropicalization(C);
###There are 2 roots, one of valuation 4, and one of valuation 0. 
###We first calculate the u-adic expansions of the root of valuation 4 up to height 10. 
C=IterationNP(C,1,10);
C[1][7]
#=
 Any[QQMPolyRingElem[1 1], 4]
 Any[QQMPolyRingElem[-1 1], 8]
=#
### The root is thus alpha=u^4-u^8+.... 
C=IterationNP(C,2,10);
C[2][7]
#=
 Any[QQMPolyRingElem[-1 1], 0]
 Any[QQMPolyRingElem[-1 1], 4]
 Any[QQMPolyRingElem[1 1], 8]
=#
##The second root is thus alpha=-1-u^4+u^8+...

###We now calculate the u-adic expansions. 

###Initialization
K = QQ;
R3, (z,v,u) = polynomial_ring(K, ["z","v", "u"]);
t=u*v;
x=u*t;
c1=0;
c2=2;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R3))
J=ideal(R3,AlgPols)
state="etale";
f=-x*z^3 - 2*x*z^2 + (x^3 - x + t^2)*z + t^2;
C=[];
w=[f,R3,AlgPols,c1,c2,r,V,state];
push!(C,w);
###We now calculate the initial tropical data. This yields no additional data here. 
C=InitialTropicalization(C);
### We calculate the first root up to height 5. 
C=IterationNP(C,1,5);
C[1][7]
#=
 Any[Any[w1, 1], 0]
 Any[QQMPolyRingElem[-w1*v^2 -w1 - 2*v - 1], 4]
=#
###Here w1^2 + w1 - v=0. This relation can be obtained from C[1][3]. 
###The power series expansions are thus alpha=w1+(-w1*v^2)/(-w1 - 2*v - 1)u^4+...
###We now calculate the remaining root. 
C=IterationNP(C,2,5);
C[2][7]
#=
 Any[QQMPolyRingElem[-1 1], 0]
 Any[QQMPolyRingElem[v 1], 4]
=#
##The power series expansion is thus alpha=-1+vu^(4)+...

###We conclude our computations by calculating the expansions of w1^2 + w1 - v=0. 

 R2,(z,v)=polynomial_ring(K, ["z","v"]);
c1=0;
c2=1;
V=[];
r=0;
AlgPols=[]
push!(AlgPols,zero(R2))
J=ideal(R2,AlgPols)
state="etale";
f=z^2+z-v;
C=[];
ww=[f,R2,AlgPols,c1,c2,r,V,state];
push!(C,ww);
C=InitialTropicalization(C);
###There are 2 roots, one of valuation 1, and one of valuation 0. 
###We first calculate the u-adic expansions of the root of valuation 1 up to height 5. 
C=IterationNP(C,1,5);
C[1][7]
#= Any[QQMPolyRingElem[1 1], 1]
 Any[QQMPolyRingElem[-1 1], 2]
 Any[QQMPolyRingElem[2 1], 3]
 Any[QQMPolyRingElem[-5 1], 4]
 =#
###The power series expansion of this root is thus alpha=v-v^2+2v^3-5v^4+...

###We now calculate the expansions for the remaining root. 
C=IterationNP(C,2,5);
C[2][7]
#=
 Any[QQMPolyRingElem[-1 1], 0]
 Any[QQMPolyRingElem[-1 1], 1]
 Any[QQMPolyRingElem[1 1], 2]
 Any[QQMPolyRingElem[-2 1], 3]
 Any[QQMPolyRingElem[5 1], 4]
=#
###The power series expansion of this root is thus alpha=-1-v+v^2-2v^3+5v^4+...
###This concludes our computation of the power series expansions of the roots.  



 
