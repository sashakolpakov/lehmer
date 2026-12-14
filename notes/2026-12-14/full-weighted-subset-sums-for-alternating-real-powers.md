# Full weighted subset sums for alternating real powers

Let $\varphi=(1+\sqrt5)/2$. For every $b\ge\varphi$, every finite set $J$ of integer exponents, and every real target $y$,
```math
       \sum_{I\subseteq J:\,\sum_{j\in I}(-b)^j=y}2^{-|I|}\le1 .       \tag{1}
```
In particular **all original positions pass the weighted test** whenever the marked unit has a negative real conjugate at most $-\varphi$. Any signed equality in a marked prime prefix is an equality at the conjugate, by the [original-prime transfer](../2026-12-13/a-sparse-signed-span-for-every-power-when-the-weighted-rank-is-small.md#transfer-at-every-prime-for-the-prescribed-short-prefix). Together with the [positive-real bound](full-weighted-subset-bounds-below-the-golden-ratio.md#the-optimal-cutoff-when-ratios-may-vary), this covers either sign of a real conjugate at absolute value at least $\varphi$.

## The forced opposite sites

Consider a finite ordered list of nonzero real numbers $u_i$ of increasing magnitudes, with alternating signs. Suppose each $|u_i|$ strictly exceeds the sum of all preceding magnitudes of the opposite sign. Assume also the list has an additional terminal entry with the next sign, satisfying the same inequality. Every submask then satisfies (1) with $u_i$ in place of the powers.

Indeed any nonempty representation has the sign of its largest site. For a fixed nonzero target on a fixed mask, let $i_0$ be the smallest possible largest site among the representations. The representation ending at $i_0$ gives
```math
                 |y|\le\sum_{j\le i_0:\,u_j u_{i_0}>0}|u_j|<|u_{i_0+1}|.
```
The terminal entry makes this estimate available also at the last site. Every other possible largest site is $i=i_0+2d$ for an integer $d\ge1$, in the indexing of the underlying alternating list. A representation ending at $i$ must use **all** of $i-1,i-3,\ldots,i_0+1$. If it omitted any such $j$, the value of the representation in its leading sign would be at least
```math
                  |u_i|-\sum_{h\lt i:\,u_hu_i<0}|u_h|+|u_j|>|u_j|\ge|u_{i_0+1}| .
```
This is impossible. In the branch ending at $i_0+2d$ delete the leading site and these $d$ forced sites and restrict the rest to a smaller mask. By induction its weighted contribution is at most $2^{-d-1}$. This includes $d=0$. Summing over the distinct nonnegative integers $d$ gives (1). For target zero only the empty word occurs, which also initializes the induction.

Consecutive magnitude ratios at least $\varphi$ imply the hypothesis, because the sum of the relative magnitudes at the preceding odd distances is strictly below
```math
             \sum_{j\ge0}\varphi^{-2j-1}=1.
```
The terminal entry can be obtained by multiplying the last term by $-\varphi$. For geometric powers translate the finite exponents into a consecutive interval and take the desired submask. The resulting weighted bound includes the empty representation.

## Quantitatively approaching the cutoff

For $L\ge2$ take the unique positive root $b_L>1$ of
```math
         P_L(X)=X^{2L-1}-\sum_{i=0}^{L-1}X^{2i} .
```
Dividing by the leading power gives $\sum_{j=0}^{L-1}b_L^{-2j-1}=1$. Hence $b_L\uparrow\varphi$ and $b_L\ge b_2>\sqrt2$ by direct substitution. At $-b_L$ the nonnegative polynomial $-P_L(-X)$ supplies a binary zero sum on $L+1$ positions of span $2L-1$. The maximum valid size at this radix is exactly
```math
                   B_a=\frac{2L-1}{2L+1}a+O_L(1).                    \tag{2}
```
Here the weighted test excludes the empty representation and counts all nonempty zero sums.

To prove the upper bound let $D$ be the omitted positions in $[0,a)$. Within $[2L-1,a)$, the endpoints of translates of the binary zero word blocked by omission $t$ are precisely those in
```math
                  C_t=\{t\}\cup\{t+1,t+3,\ldots,t+2L-1\}.
```
An unblocked endpoint gives a distinct zero representation of weight $2^{-L-1}$. Thus the union of the $C_t$ for $t\in D$ omits at most $H=2L-1+2^{L+1}$ sites of $[0,a)$. There are at most $H+2$ sets $C_t$ disjoint from all the others. Indeed for $t+2<a$ such a set forces $t+2$ to be uncovered. Any other $u$ covering it would have $0<|u-t|\le2L-1$. If the distance is odd, the earlier set covers the later starting point. If it is even, it is at most $2L-2$ and both sets cover the point one after the later start. Here $L\ge2$, and $C_t$ itself omits $t+2$.

Write $d_z$ for the number of sets containing $z$, including points beyond the last original site. The loss in union size from overlaps is $\sum_z(d_z-1)_+$. This is at least half the total incidences at multiply covered points, and hence at least $(|D|-H-2)/2$. Since each set has size $L+1$ and their union contains at least $a-H$ points, this gives $a-H\le(L+1/2)|D|+(H+2)/2$. This proves the upper half of (2).

Conversely retain residues $0,1,\ldots,2L-2$ modulo $2L+1$, omitting two adjacent sites per period. The retained signs alternate. For any retained site at least one of the preceding two omitted neighbors in the preceding gap has opposite sign and distance at most $2L-1$: for residue $i$ choose the opposite sign among the preceding residues represented by $-1,-2$. In the bilateral sequence the opposite-sign tail of the relative magnitudes therefore sums to at most
```math
                \frac{b}{b^2-1}-b^{-(2L-1)}\le1
               \qquad (b=b_L).
```
Here $1+b_L-b_L^2=b_L^{-(2L-1)}$ follows by multiplying $P_L$ by $X^2-1$, and $b_L^2-1>1$. The actual sum on any finite prefix is strictly smaller. The same property holds at every larger $b$, by monotonicity of the retained geometric tail. Use the next retained position for the terminal entry in the forced-site proof. Thus the displayed mask passes on **every width** at every negative radix $-b$ with $b\ge b_L$. There are at least $(2L-1)a/(2L+1)$ retained sites in each prefix, proving the lower half of (2).

The **same periodic mask works for positive powers** of every $b\ge b_L$. At any selected site the sum of all preceding selected powers except the most recent is strictly smaller than the current power. To verify this at $b=b_L$, consider the normalized tail of the full list beyond the immediate predecessor. Its sum exceeds one by
```math
                 \sum_{j\ge2}b^{-j}-1=\frac{b^{-2L}}{b-1}.
```
At residue $i>0$ the immediate predecessor is present. The omitted pair at distances $i+1,i+2$ removes at least $(b+1)b^{-2L}$ from this tail because $i+2\le2L$. This suffices since $b^2>2$. At residue zero all preceding selected powers together contribute less than $\sum_{j\ge3}b^{-j}=1/(b^2(b-1))\le1$, by $b\ge b_2$ and $b_2^2(b_2-1)=1$. The estimates persist for larger $b$ by monotonicity of the actual normalized tails. Thus at most two selected sites can be largest in representations of one positive target: the third largest would have magnitude exceeding the sum up to the smallest candidate. Removing the largest site in each branch costs $1/2$ and proves the full weighted cap on the selection by induction.

Consequently $(2L-1)/(2L+1)$ is the **exact worst limiting retained fraction among real radices of magnitude at least $b_L$**. The upper bound is attained at $-b_L$ and the lower bound holds on each prefix with one common selection. For $b_L\le r<b_{L+1}$ the worst fraction over magnitudes at least $r$ lies between $(2L-1)/(2L+1)$ and $(2L+1)/(2L+3)$. Since $1+b_L-b_L^2=(\varphi-b_L)(b_L+1/\varphi)$, its deficit from one is asymptotic to
```math
                     \frac{2\ln\varphi}{\ln(1/(\varphi-r))}
                     \qquad(r\uparrow\varphi).
```

These examples transfer to arbitrarily large eligible prime inputs for each $L$. Indeed $(X^2-1)P_L=X^{2L-1}(X^2-X-1)+1$. On the circle the squared modulus of $X^2-X-1$ is $1+4\sin^2\theta$ at $X=e^{i\theta}$. Rouché with a constant $0<u<1$ in place of one gives just one exterior root, and continuity gives at most one in the limit. The only possible circle roots in the limit are $1,-1$, and neither is a root of $P_L$. Hence $P_L$ has the one exterior root $b_L$ and all remaining roots strictly inside. Its integral unit constant implies irreducibility, since any monic integer factor omitting the exterior root would have nonzero constant term of modulus less than one. The negative unit has measure $b_L<2$. Infinitely many primes divide values of its minimal polynomial, and the norm bound $p\le 2^{2L-1}b_L^h$ for order $h$ at any such reduction gives $h\ge\lceil\log_2 p\rceil$ eventually. The norm of a nonzero signed word of width $a$ is at most $a^{2L-1}b_L^a<p$ eventually at these prime inputs. Thus the entire binary equality partition survives and the finite-width estimates transfer.

## The same first-order deficit restricted to negative Salem marks

For $M\ge3$ form the nonnegative binary palindrome
```math
              F_M(X)=1+\sum_{j=0}^{M-1}X^{2j+1}+X^{2M}.
```
Put $P=X^2-X-1$ and $`P^*=1-X-X^2`$. Direct multiplication gives
```math
           (X^2-1)F_M(-X)=X^{2M}P-P^* .
```
At $X=1$, $F_M(-1)=2-M<0$. At $X=\varphi$ the right side is positive. Hence there is a root $c_M\in(1,\varphi)$. As in Rouché's argument above, multiplying $`P^*`$ by $0<u<1$ and letting $u\uparrow1$ shows there is at most one exterior root, counted with multiplicity. The monic reciprocal palindrome has the reciprocal as its unique interior root. The minimal polynomial of $c_M$ contains that reciprocal by its unit norm, and the other conjugates lie on the circle. A reciprocal quadratic would have integer trace strictly between $2$ and $5/2$, so $c_M$ is Salem. Its defining equation is
```math
                1+c_M-c_M^2=c_M^{-2M}(c_M^2+c_M-1).
```
In particular $b_{M-1}<c_M<b_M$. For the first inequality evaluate the numerator $`X^{2M}P-P^*`$ at $b_{M-1}$ using $b_{M-1}^{2M-3}(1+b_{M-1}-b_{M-1}^2)=1$. Its value is $-(b_{M-1}-1)^2(b_{M-1}+1)<0$. At $b_M$ it is $b_M^2-1>0$. Uniqueness of the exterior root gives both comparisons.

The degree of $c_M$ is $2M$ if $3\mid M$ and $2M-2$ otherwise. For this calculation set $`R=P^*/P`$. If a root of unity $v$ of order divisible by four is a root of $F_M(-X)$, its conjugate $-v$ satisfies the same equation, so $R(-v)=R(v)$. The numerator of $R(-X)-R(X)$ has zeros only at $0,1,-1$. Neither endpoint is a root of $F_M(-X)$. If the order is odd, the conjugate $v^2$ gives $R(v^2)=R(v)^2$. If the order is twice an odd number, the conjugate $-v^2$ gives $R(-v^2)=R(v)^2$. The numerators in these last two tests have, respectively, only the roots of
```math
         (X-1)(X+1)\Phi_3(X),\qquad (X-1)(X+1)\Phi_6(X).
```
At a primitive third root $R(v)=v$ and $v R'(v)/R(v)=-1/2$. At a primitive sixth root these values are $v^2,1/2$. Thus exactly the order-six factor occurs for $M\equiv1\pmod3$, exactly the order-three factor for $M\equiv2\pmod3$, and both are absent for $3\mid M$. They are simple since $2M\ne\pm1/2$. Every other irreducible factor besides the Salem factor is cyclotomic by Kronecker's theorem. In particular $F_M$ itself is irreducible for $3\mid M$. Here is an exact check of the rational-function computations.

```gp
P=x^2-x-1; R=Polrev(Vec(P))/P;
q1=numerator(subst(R,x,-x)-R); q2=numerator(subst(R,x,x^2)-R^2); q3=numerator(subst(R,x,-x^2)-R^2);
if(poldegree(q1)!=3||q1%(x*(x^2-1))!=0,error("even rotation"));
if(poldegree(q2)!=8||q2%((x-1)^3*(x+1)*polcyclo(3)^2)!=0,error("squaring"));
if(poldegree(q3)!=8||q3%((x-1)*(x+1)^3*polcyclo(6)^2)!=0,error("signed squaring"));
for(j=1,2,my(v=Mod(x,polcyclo(3*j)));if(subst(R,x,v)!=v^j||subst(x*deriv(R)/R,x,v)!=(2*j-3)/2,error("primitive root")));
```

At $-c_M$ every intact translate of the support of $F_M$ gives a nonempty representation of zero of weight $2^{-M-2}$. Each omission blocks at most $M+2$ translates. Thus the asymptotic omitted fraction is at least $1/(M+2)$ and, by the periodic bound at $b_{M-1}$, at most $2/(2M-1)$. In particular the optimal loss is asymptotic to $1/M$, equivalently twice the reciprocal degree. This example also forces the same worst-fraction asymptotic $2\ln\varphi/\ln(1/(\varphi-r))$ above when restricted to **negative Salem marks**. For $b_L\le r<b_{L+1}$ one can take the smallest multiple $M$ of three at least $L+2$. Then $c_M>r$, $M=L+O(1)$, and the palindrome is irreducible. The norm and order arguments used for the Pisot family transfer these bounds to arbitrarily large eligible primes for each such mark.

## A nonreal family whose maximum conjugate modulus tends to one

For $h=2^j$ with $j\ge1$, the same fraction is attained by the monic binary polynomial
```math
                      A_h(X)=-P_L(-X^h).
```
It is irreducible, has no real root, and has exactly $h$ exterior roots, all of modulus $b_L^{1/h}$. In particular the maximum modulus tends to one with unbounded $h$. For fixed $L$ its roots at the original primes satisfy
```math
             \frac{2L-1}{2L+1}a\le B(p,x)
                  \le \frac{2L-1}{2L+1}a+O_L(h)                      \tag{3}
```
whenever $h\le a$ and the prime is sufficiently large in terms of $L$. The bound is uniform in $h$. In particular (3) gives the exact limiting fraction when $h=o(a)$, including sequences with $h\to\infty$.

To verify irreducibility, take $K=\mathbb Q(\alpha)\subset\mathbb R$ with $\alpha=-b_L$. Its degree $d=2L-1$ is odd and the norm of $\alpha$ is $-1$. Thus $\alpha$ is negative in this real embedding and cannot be a square in $K$. Also $\alpha=-4u^4$ with $u\in K$ is impossible: taking absolute norms and rational 2-adic valuations would give $0=2d+4v_2(N_{K/\mathbb Q}(u))$. In $K_1=K(\gamma_1)$ with $\gamma_1^2=\alpha$, a square $(u+v\gamma_1)^2=\pm\gamma_1$ would have $u^2+\alpha v^2=0$ and $2uv=\pm1$, again implying $\alpha=-4u^4$. Hence neither sign of $\gamma_1$ is a square. Successively choose $\gamma_i^2=\gamma_{i-1}$ and set $K_i=K_{i-1}(\gamma_i)$. Each extension is quadratic: the norm of either sign of $\gamma_i$ to $K_{i-1}$ is $-\gamma_{i-1}$, a nonsquare by induction. This proves $[K_j:K]=h$ and irreducibility of $A_h$. For real $X$ all coefficients of $A_h$ are nonnegative and its constant is one, giving the asserted absence of real roots since all exponents are even.

For a root $\gamma$ with $\gamma^h=-b_L$, the first $h$ powers of $\gamma$ are independent over $K$. Each target determines its subtotal on every lane of positions modulo $h$. Apply the periodic lower selection within each lane: the per-lane bounds include the empty word, so their product is at most one. The lower bound in (3) follows on summing the number of retained sites. For the upper bound, in each lane the number of intact translates of the binary zero relation is at most $2^{L+1}$. The preceding overlap argument therefore bounds the number retained there by $(2L-1)/(2L+1)$ times the lane length plus $O_L(1)$, giving (3).

For completeness, the logarithmic measure of $A_h$ is $\ln b_L$, independent of $h$. At any prime root $x$, a nonzero native reading of a signed word of width $a$ has integral norm at most $a^{dh}b_L^a$. This is less than $p$ for all sufficiently large primes at fixed $L$ and every $h\le a$, since $a=\lfloor\log_2\lceil\log_2 p\rceil\rfloor$. Thus every binary equality at the prime lifts. If the order is $u$, the norm of $1-\gamma^u$ gives $p\le2^{dh}b_L^u$, implying $u\ge\lceil\log_2p\rceil$ uniformly in the same range. For every fixed $h$ infinitely many primes divide values of $A_h$ at integers: at a large multiple of any proposed finite list of primes, $A_h$ is greater than one and is one modulo every prime listed. Hence primes can also be chosen successively with $h\to\infty$ and $a/h\to\infty$.

## A finite prime input

At $L=2$, take $p=2^{3217}-1$ and $x$ the unique root of $X^3+X^2+1$ in $\mathbb F_p$. The Lucas–Lehmer test and a polynomial gcd certify primality and uniqueness. Here $a=11$ and the order is at least 3217 by the norm estimate $8(3/2)^{3217}<p$ and $b_2<3/2$. The ordinary signed readings transfer since $11^3(3/2)^{11}<p$. On this prefix the exact largest valid mask has ten sites. For the full mask the maximum weight of nonempty subsets at one residue is $19/16$. Omitting site nine suffices for the weighted cap. The following PARI/GP calculation tests these two masks, which also certifies optimality since the full mask is the only eleven-site choice.

```gp
h=3217; p=2^h-1; u=Mod(4,p); for(j=1,h-2,u=u^2-2); if(!isprime(h)||u!=0,error("Lucas-Lehmer"));
f=Mod(1,p)*(x^3+x^2+1); if(poldegree(gcd(lift(Mod(Mod(1,p)*x,f)^p)-x,f))!=1,error("field root"));
if(8*(3/2)^h>=p||11^3*(3/2)^11>=p,error("norm bounds"));
heaviest(mask)={
  my(T=Map(),u=Mod(x,x^3+x^2+1),j=mask,best=0);
  while(j,my(y=sum(i=0,10,bittest(j,i)*u^i),v=0);
    mapisdefined(T,lift(y),&v); v+=2^(11-hammingweight(j));
    mapput(T,lift(y),v); best=max(best,v); j=bitand(j-1,mask));
  best/2^11
};
if(heaviest(2^11-1)!=19/16||heaviest(2^11-1-2^9)>1,error("weighted optimum"));
```
