
function FactorDomain(S,I,f2)
    ##This is a general purpose factorization function for polynomials defined over a domain A=S/I of finite type over a field K.
    ##Input:
    ##S is a polynomial ring in n+1 variables over a field K. 
    ## The first variable is assumed to be the variable of the polynomial f2.
    ## I is an ideal in S. It is assumed to be prime and independent of the first variable.
    ##Output:
    ## A list of irreducible factors of f2 in S modulo I.  
    J=ideal(S,[f2]);
    J1=I+J;
    J1=radical(J1);
    C=primary_decomposition(J1);
    c=length(C);
    r=degree(f2,1);
    T=[];
    for i in 1:c 
        K=groebner_basis(C[i][1])
        kk=length(K)
        K2=[K[1]]
        for j in 1:kk
            KK=K[j]
            d2=degree(K2[1],1)
            d=degree(KK,1)
            if d2!=0 
                if d!=0
                    if d < d2
                    K2[1]=KK
                    end
                end
            end
            if d2==0 
                if d!=0
                    K2[1]=KK
                end
            end 
        end 
        push!(T,K2[1])
    end
    return T
end 

function FilterFactor(R,S)
    S2=[];
    z=gens(R)[1];
    for g in S 
        if degree(g,1)>0
            if g==z 
            else
                push!(S2,g)
            end
        end

    end
    return S2;
end


###Example 1
### We are interested in calculating an irreducible factorization of the polynomial z^2-x
### over the domain C=K[x,y]/(y^2-x^3). 
#=K = QQ;
S, (z, x, y) = polynomial_ring(K, ["z", "x", "y"]);
f1 = y^2 - x^3;
#Here f1 gives the relations of the domain. 
I = ideal(S, [f1]);
f2 = z^2 - x;
FactorDomain(S,I,f2)
=#

###Output: 
#2-element Vector{Any}:
# -z*y + x^2
# z*y + x^2



###Example 2
#= K=QQ
S, (z, x, y) = polynomial_ring(K, ["z", "x", "y"])
f1=x^5-2 
f2=z^5-2 
I=ideal(S,[f1])
f3=FactorDomain(S,I,f2)[3]
f3=evaluate(f3,[y,x,y])
I=ideal(S,[f1,f3])
f4=FactorDomain(S,I,f2)  =#



