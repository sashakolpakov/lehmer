# Prime-field orders of norms from nonsplit factors of a marked polynomial

Let $P$ be a reciprocal marked unit polynomial of degree $d=2s$ at the original prime $p$. Put $n=\lceil\log_2p\rceil$, $a=\lfloor\log_2 n\rfloor$, and $H=\ln M(P)$. In the colliding case the short-prefix transfer gives $d<a$. The following test works even when the spacing gcd is one and every residue root of $P$ has large multiplicative order. It uses the orders of the **constant terms of factors of $P$ over the prime field**. [Original-prime reduction](one-gcd-class-at-the-original-prime-with-a-bound-at-every-order-drop.md)

Choose $1\le f\le s$ and put $D=2^f\binom sf$. For a Salem mark, suppose $A$ is a monic irreducible factor of $\bar P$ over $\mathbb F_p$ of degree $f$, distinct from its monic reciprocal, and put $`T=\mathop{\mathrm{ord}}_p((-1)^f A(0))`$. At all sufficiently large original primes $\bar P$ is squarefree. For $T>2$ one has the two lower bounds
```math
 H\ \ge\ \frac{d}{fD}\max\left\{
 \frac{2\ln p-D\ln2}{T},
 \ \frac{2\ln p-D\ln\lVert\Phi_T\rVert_1}{\phi(T)}
 \right\}.
```
Here $\Phi_T$ is cyclotomic, $\phi$ is Euler's totient, and the coefficient norm is the sum of the absolute values of the coefficients. The threshold permits growing $f$. For every fixed $C>0$, if $\phi(T)\le Cdn/(fD)$ on a sequence of eligible inputs, then
```math
                     H\ge(2\ln2-o(1))/C.
```
For a Salem mark this retains every $`k`$th position with distinct sums for any fixed integer $k>C/2$ at all sufficiently large primes in the sequence. All positions pass the weighted test for $C<2\ln2/\ln\varphi$, where $\varphi$ is the golden ratio. These implications use $b=e^H$ for the exterior Salem root, largest-term comparison at $b^k\ge2$, and the full weighted bound at $b\ge\varphi$. They also apply to the negative of a Salem number, using the magnitude of its exterior root. [Real bounds and transfer](full-weighted-subset-sums-for-alternating-real-powers.md)

The order being tested can be much smaller than the order of a root $u$ of $A$ in $\mathbb F_{p^f}$. The actual prime-field constant is the norm $u^{(p^f-1)/(p-1)}$. The concluding example has a quadratic factor with root order exceeding $10^{57}$ and norm order 217.

## Counting all conjugate products of the same order

Write the characteristic-zero roots as $z_i^{\pm1}$ for $1\le i\le s$. Form the monic degree-$`D`$ polynomial $R_f$ whose roots, with multiplicities, are the products of $f$ elements obtained by choosing distinct inverse pairs and one member in each chosen pair. Galois invariance gives integral coefficients, inversion gives reciprocity, and every root is a unit. A transitive count is unnecessary. Each oriented root occurs in exactly $fD/d$ products, so
```math
                  \ln M(R_f)\ \le\ (fD/d)H .
```
Equality holds when there is only one exterior pair and every other root lies on the circle. In that case a product cannot contain both the expanding and the contracting root. For a Salem mark no product is torsion. Indeed take any selected pair and an embedding sending its chosen element to the exterior real root. Every other selected pair maps to the unit circle, so that embedding of the product has modulus exceeding one.

For an arbitrary reciprocal signature, delete the cyclotomic factors of $R_f$ with all their multiplicities and call the remaining monic integral polynomial $B_f$. Its Mahler measure is unchanged, and its roots do not have finite order. For $T$ coprime to $p$ put
```math
                m_T=\deg\gcd(\bar B_f,\bar\Phi_T).
```
For $m_T>0$ the same two bounds work with $m_T\ln p$ in place of $2\ln p$. This gives a test on every reciprocal signature, including when all eligible inputs have high order. Indeed multiplication by $\Phi_T$ on $\mathbb Z[Y]/B_f$ has nonzero determinant and its reduction has nullity $m_T$. The absolute resultant is therefore divisible by $p^{m_T}$. Its root-product upper bound is $\lVert\Phi_T\rVert_1^D M(R_f)^{\phi(T)}$. Using $Y^T-1$ gives the alternative upper bound $2^D M(R_f)^T$ with at least the same divisibility. In the Salem case, the roots of $A$ and the roots of its reciprocal are disjoint Frobenius orbits, so they choose distinct inverse pairs. Their products $(-1)^fA(0)$ and its inverse are two roots of $\bar R_f$, distinct at $T>2$. This proves the stated special case. For arbitrary reciprocal marks the same reasoning works without a cyclotomic check whenever $\phi(T)>D$. A characteristic-zero torsion product then cannot reduce to an element of order $T$, because its order would be a multiple of $T$ and its degree would exceed $D$.

The error estimates are uniform. We have $D\le3^s\le n^{(\log_2 3)/2}=o(n)$. In the more general test with $\phi(T)\le C m_Tdn/(fD)$, the inequality $T\le2\phi(T)^2$ gives $T=n^{O(1)}$. Also $\ln\lVert\Phi_T\rVert_1\ll \tau(T)\ln(2T)=T^{o(1)}$ for growing $T$. For example, in the divisor product for $\Phi_T$, truncate each reciprocal geometric series at degree $T$, multiply coefficient norms, and retain degrees through $\phi(T)$. Thus $D\ln\lVert\Phi_T\rVert_1=o(n)$ uniformly since $d<a$. It follows that $H\ge(\ln2-o(1))/C$ under this latter hypothesis. Taking $\phi(T)\le Cdn/(fD)$ and $m_T\ge2$ gives the stronger displayed bound. For an arbitrary reciprocal signature a fixed positive lower bound on $H$ gives a positive fraction of the original positions by the native dissociation estimate. The input-prime squarefree assertion follows from $`|\mathop{\mathrm{disc}} P|\le d^d M(P)^{2d-2}<p`$ for all sufficiently large $p$, since $M(P)\le\sqrt a$. [Native extraction](../2026-12-13/how-many-original-power-positions-survive-deleting-disjoint-signed-returns.md#numerical-constant-and-integer-amplification) · [Cyclotomic coefficient and totient estimates](../2026-12-13/totient-bounds-for-dissociated-power-positions-at-the-double-logarithmic-width.md#a-resultant-at-the-actual-order)

## Recovering an order from a self-reciprocal residue factor

There is a canonical choice of relative norm even for an irreducible monic self-reciprocal factor $A$ of even degree at $p$. Write $\deg A=2^k l$ with $k\ge1$ and $l$ odd, and choose a root $v$ of $A$. Instead of the norm to the prime field, which equals one, take
```math
     u=v^{(p^{2^k l}-1)/(p^{2^k}-1)}
       \ \in\mathbb F_{p^{2^k}},\qquad T=\mathop{\mathrm{ord}}(u).
```
This is the signed constant of one irreducible factor after extending the residue field to $\mathbb F_{p^{2^k}}$. Its $l$ terms are $v^{p^{2^k j}}$ for $0\le j<l$. The inverse of $v$ is obtained by the Frobenius shift $2^{k-1}l$, the unique element of order two in its orbit action. Thus the selected terms come from distinct inverse pairs and $u$ is a root of $\bar R_l$. On $u$ the same shift acts by inversion, and is congruent to $2^{k-1}$ modulo $2^k$. Consequently if $T>2$, its Frobenius orbit has length **exactly $2^k$**, since it is not fixed by the shift $2^{k-1}$. Hence $m_T\ge2^k$ whenever the selected product lifts nontorsion, in particular for every Salem mark. The general estimate gives $H\ge(\ln2-o(1))/C$ if $\phi(T)\le C 2^k d n/(lD)$ with $D=2^l\binom sl$. This test uses the order after taking the relative norm even if every residue factor apart from the linear pair is self-reciprocal. The next parity argument ensures that for $s$ a power of two this result applies in every reciprocal signature, because $l$ is odd.

## Deciding when torsion can occur

There is an elementary uniform class in every reciprocal signature. **If $s$ is a power of two and $f$ is odd, $R_f$ has no cyclotomic factor.** Hence the prime-field norm-order test for Salem marks, with its same explicit constants, also bounds $H$ in this class. This applies to a product $A$ of several factors as well as to one irreducible factor, provided $A$ is squarefree and coprime to its reciprocal. The chosen roots then come from different inverse pairs and their product is still the signed constant term. The ordinary selection estimate in general signature follows from the lower bound on $H$.

For the proof regard $z_i$ as vectors $u_i$ in the group generated by all conjugates modulo torsion, tensored with $\mathbb Q$ and written additively. Galois acts by signed permutations on the $s$ labels. A torsion product would give a relation vector in $`\{0,1,-1\}^s`$ supported on $f$ labels. Modulo two its signed Galois translates are ordinary permutations of a binary vector of odd weight. The action on inverse pairs is transitive. When $s$ is a power of two, a Sylow two-subgroup of that action is itself transitive: choose it to contain a Sylow two-subgroup of a point stabilizer and use the orbit-stabilizer formula.

For a transitive finite two-group $S$ on $s$ points, the translates of **every** odd-weight vector $v$ span $\mathbb F_2^s$. To see this, any nonzero quotient of the permutation module has a nonzero map to the trivial module. Indeed a two-group acting on a nonzero dual vector space over $\mathbb F_2$ has a nonzero fixed vector by counting its orbits modulo two. If the span of the translates of $v$ were proper, pull this functional back from the quotient to the full permutation module. The only nonzero invariant functional there is summation of the coordinates, by transitivity, and it does not vanish on $v$. This contradiction proves spanning. The integer matrix of signed translates therefore has full rational rank, forcing every $u_i=0$, contrary to nontorsion. More generally this last rank argument rules out any individual torsion product whose support has a full-rank binary incidence matrix of Galois translates, without a hypothesis on $s$.

For bounded $B$ there is a uniform percentage in another class, allowing arbitrary $s$ and arbitrary $f$ with $\gcd(s,f)\le B$. Use the usual reciprocal normalization by grouping conjugates with torsion quotients and multiplying inside each class; $2s$ is the normalized degree and $H$ is unchanged. Suppose a monic degree-$`f`$ divisor $A$ of its reduction is coprime to its reciprocal. Assume either its signed constant term is $\pm1$, or its order $T>2$ satisfies $\phi(T)\le Cdn/(fD)$ for fixed $C>0$. Then the original positions retain a fixed positive fraction depending only on $B,C$. Indeed measure above two already gives a uniform fraction. At measure at most two and unbounded normalized degree the Galois action has blocks of equal size $b\to\infty$, and the support of any multiplicative relation modulo torsion is a union of whole blocks. A torsion product in $R_f$ would force $b\mid s$ and $b\mid f$, which is impossible for sufficiently large degree. For $T>2$ the two distinct residue norms now give the bound just proved. At $T=1,2$ even a single norm would give $\ln p\le D\ln2+T(fD/d)H=o(\ln p)$, so this alternative can occur only in bounded normalized degree or above the fixed measure cutoff. A bounded-degree nontorsion unit below a fixed measure ceiling ranges over a finite set, completing the proof. [Galois action on the support of a relation and the original transfer](the-only-rotated-gcd-profile-left-at-small-measure.md#every-absolute-coefficient-in-a-relation-occurs-on-whole-blocks)

Several small norm orders can be combined **at one original prime**, even if every individual $\gcd(f,s)$ grows. In the normalized reciprocal polynomial choose any number of monic divisors $A_j$ coprime to their respective reciprocals as above. For each $j$ require either a signed constant term $\pm1$ or $\phi(T_j)\le Cdn/(f_jD_j)$, where $f_j=\deg A_j$ and $D_j=2^{f_j}\binom{s}{f_j}$. Partition the $s$ inverse pairs by which of the $A_j$ contain a member of the pair. If the gcd of the sizes of the nonempty parts is at most a fixed $B$, a fixed positive fraction of original sites has distinct sums. In particular it is enough for the tests to isolate **one inverse pair**. All the part sizes can be read in $\mathbb F_p[X]$ by refining with the monic reciprocal products $A_j A_j^\vee$ using gcds and exact quotients, and then taking half-degrees.

To prove this, suppose there are inputs passing these norm tests with retained fractions tending to zero. Their logarithmic measures tend to zero and their normalized degrees tend to infinity by the native selection inequality and finite degree bounds. Any selected product whose native lift is nontorsion gives a contradiction. Its minimal polynomial divides the cyclotomic-free $B_{f_j}$, so its own reduction is a root of $\bar B_{f_j}$. At $T_j>2$ reciprocity supplies the inverse as well. All error estimates above are uniform over the selected $f_j,T_j$; no error is summed over the family. At $T_j\le2$ a single nontorsion lift is likewise impossible by the binomial norm bound. Thus all the selected products are native torsion relations, and the support of each is a union of the same Galois blocks. Every part of their common refinement is then a union of whole blocks. Its size is divisible by $b\to\infty$, contradicting the bounded gcd. The proof gives a percentage uniform in the number of tests as well as the degree. A uniform bound when every such test fails to isolate a bounded gcd remains open.

## A gcd-one prime input with two nonsplit quadratics

Take
```math
 P=X^6-X^4-X^3-X^2+1,\qquad
 p=9639698963060792408990542428792783518976014691938239801 .
```
At either linear root of $P\bmod p$ the order is $401654123460866350374605934533032646624000612164093325$. Here $n=183$, $a=7$. The two irreducible quadratic factors have norm order exactly $217$, while their root orders are $1045907337492095976375473853524017011808897594075299018517$. The polynomial $P$ is a signed Salem polynomial; its trace polynomial is $Y^3-4Y-1$. Its irreducibility and degree six make its signed support a minimal relation at width seven, by the original signed transfer. The support itself has spacing gcd one. In particular the selection estimate holds inside the remaining gcd-one class.

At $f=2$ we have $D=12$ and $fD/d=4$. The two norm residues alone give
```math
                      H\ge\frac{2\ln p-12\ln2}{868}>0.28.
```
In particular $b^2>\varphi$ and $b^3>2$. The original weighted test passes on at least $\lceil a/2\rceil$ sites, and the ordinary distinct-sums test on at least $\lceil a/3\rceil$ sites, at every width marked by this polynomial. The exact checks below establish the requisite inequalities without decimal logarithms. Infinite prime realization follows by taking primes dividing values of $P$, since $b<2$ and the nonzero norm of $\alpha^u-1$ for a root reduction of order $u$ is at most $2^6 b^u$.

~~~gp
p=9639698963060792408990542428792783518976014691938239801;
P=x^6-x^4-x^3-x^2+1; Q=y^3-4*y-1; T=217;
if(!isprime(p)||logint(p,2)+1!=183||!polisirreducible(P)||P!=x^3*subst(Q,y,x+1/x),error("source"));
if(polsturm(Q,[-2,2])!=2||polsturm(Q,[2,5/2])!=1,error("Salem signature"));
F=factormod(P,p); if(matsize(F)[1]!=4,error("factor count"));
uo=401654123460866350374605934533032646624000612164093325;
vo=1045907337492095976375473853524017011808897594075299018517;
for(i=1,4,my(A=F[i,1]);if(poldegree(A)==1,if(znorder(-polcoef(A,0))!=uo,error("linear order")),if(poldegree(A)!=2||znorder(polcoef(A,0))!=T||fforder(ffgen(A))!=vo,error("norm and root orders"))));
W=matcompanion(P); w=List(); for(i=1,5,for(j=i+1,6,listput(w,[i,j]))); v=Vec(w); m=#v;
V=matrix(m,m,i,j,W[v[i][1],v[j][1]]*W[v[i][2],v[j][2]]-W[v[i][1],v[j][2]]*W[v[i][2],v[j][1]]);
R=charpoly(V)/(x-1)^3;
if(poldegree(R)!=12||poldegree(gcd(Mod(1,p)*R,Mod(1,p)*polcyclo(T)))!=2,error("exterior product"));
if((p^2/2^12)^3<=2^868||(p^2/2^12)^2<=(5/3)^868||(5/3)^2-5/3-1<=0,error("retained positions"));
~~~

## A gcd-one input with just one self-reciprocal nonlinear factor

Take the signed Salem polynomial $P=X^8-X^5-X^4-X^3+1$ and the 520-bit prime in the calculation below. Its only nonlinear residue factor is a self-reciprocal sextic. Every residue root has order greater than one million. Over the quadratic residue extension the signed constant of a cubic factor has order just $251$. Thus $k=1$, $l=3$, $D=32$ and $lD/d=12$. The relative norm test gives
```math
                  12\cdot251 H\ \ge\ 2\ln p-32\ln2
                                     \ >\ 12\cdot251(\ln2)/3.
```
Consequently at least one in three original positions have distinct sums at every width for this marked factor. The prime itself has width nine; the irreducible signed word has degree eight and spacing gcd one. The order check looks for $v^{Bj}=v^i$ with $1\le j\le B$ and $0\le i<B$. Every positive order at most $B^2$ would give such an equality by division with remainder.

~~~gp
P=x^8-x^5-x^4-x^3+1; Q=y^4-4*y^2-y+1; T=251;
p=2027393379702700213159233385103914409011165338824520435459116081303366939252690747079682027399211075130655596778080684424090852508280747878468432929670904647;
if(!isprime(p)||logint(p,2)+1!=520||!polisirreducible(P)||P!=x^4*subst(Q,y,x+1/x),error("input"));
if(polsturm(Q,[-2,2])!=3||polsturm(Q,[2,5/2])!=1,error("signature"));
F=factormod(P,p); if(vector(matsize(F)[1],i,poldegree(F[i,1]))!=[1,1,6],error("factorization"));
large(v,B)={my(baby=Set(vector(B,j,v^(j-1))),w=1,g=v^B);for(j=1,B,w*=g;if(setsearch(baby,w),return(0)));1};
for(i=1,3,my(A=F[i,1],v=if(i<3,-polcoef(A,0),ffgen(A)));if(!large(v,1000),error("small native order")));
A=F[3,1]; v=ffgen(A); u=v^((p^6-1)/(p^2-1));
if(u^T!=1||u==1||!isprime(T)||u^p!=1/u,error("quadratic-field order"));
if(3*(2*logint(p,2)-32)<=12*T,error("one third"));
~~~
