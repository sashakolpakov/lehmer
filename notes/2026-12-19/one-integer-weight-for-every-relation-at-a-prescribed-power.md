# One integer weight for every relation at a prescribed power

One integer $a$ controls all the successive minima of a list of doubled powers. The construction uses an initial segment multiplied by $x^{\ell b}-a$ together with a progression of stride $\ell$. It gives a finite error bound uniform in the degree, number of positions and stride in the ranges below. It also gives a test in one prime cycle using only an intersection with an interval.

## A finite interval test

For a sufficiently large integer $D$, let $q$ be the first prime greater than $D^2$ and set $N=8Dq$. Work at an $N$-bit prime $p$, with $x$ of order at least $N$. Require one signed equality

~~~math
                 x^j+\sum_{i=0}^{j-1} c_i x^i=0,\qquad
      1\le j\le D,\qquad c_0=\pm1,\qquad |c_i|\le2^{D+1}.             \tag{1}
~~~

All coefficients are integers. For $m\ge1$ define, in $\mathbb F_p$,

~~~math
     I_m=\{u:0<|u|<2^m,\ u\in\mathbb Z\}\bmod p,\qquad
     B_m=\left\{\sum_{i=0}^{D-1}v_i x^i:
                     v_i\in\mathbb Z,\ |v_i|<2^m\right\}.
~~~

For $2\le a\le D^{10}+1$ record the first $m$ with

~~~math
                       (x^q-a) B_m\cap I_m\ne\varnothing.             \tag{2}
~~~

This just compares differences of subset sums of ordinary powers and their doubles with differences of binary integers. Use $q$ for an answer greater than $q$, including if no test through $q$ succeeds. Let $t_D$ be $\ln2/q$ times the minimum, over the eligible pairs $p,x$, of the **lower median** of the recorded depths over $a$.

Write $h_D$ for the least log Mahler measure of a nontorsion algebraic unit of degree at most $D$.

**Theorem 1.** We have

~~~math
               \boxed{\displaystyle
                   |t_D-h_D|\ll\frac{D\ln D}{q}.}                    \tag{3}
~~~

In particular the following is equivalent to [uniform exponential growth of ordinary binary subset sums](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#two-lists-in-a-prime-cycle).

> There is a constant $0<c<1$ such that for every sufficiently large $D$ and every eligible $p,x$, at least one $a$ from the displayed range makes $(x^q-a)B_{\lfloor cq\rfloor}$ disjoint from $I_{\lfloor cq\rfloor}$.

One can replace “at least one” by “at least nine tenths of the choices”. Only the nonzero part of the interval is tested. The digit sums making up $B_m$ may have collisions among themselves.

## A uniform result on the integer relations

Let $y$ be a nontorsion algebraic unit of degree $d\le D$, with log measure $H\le D^4$. Choose any $1\le b,\ell\le D^4$ with

~~~math
                    [\mathbb Q(y^\ell):\mathbb Q]=d.
~~~

Let $Q$ be the minimal polynomial of $y$. Consider the following $b+d$ entries

~~~math
         1,y^\ell,\ldots,y^{(b-1)\ell},\qquad
                (y^{b\ell}-a)(1,y,\ldots,y^{d-1}).                  \tag{4}
~~~

The last $d$ entries are independent. Write $\lambda_1\le\cdots\le\lambda_b$ for the successive minima in maximum norm of the lattice of integer relations.

**Theorem 2.** For any fixed $\epsilon>0$, for at least a fraction $1-\epsilon$ of the integers $2\le a\le D^{10}+1$ we have simultaneously

~~~math
       \boxed{\displaystyle
             |\ln\lambda_i-\ell H|\ll_\epsilon d\ln D
                       \qquad(1\le i\le b).}                         \tag{5}
~~~

The upper bound holds for **all** $a$ with an absolute implied constant. The same good choices work at every digit depth.

For example, let $y=\beta^q$ with $\beta$ of degree $D$ and log measure $h<\ln2$, and suppose $\beta^{2q}$ still has degree $D$. At $b=D$, $\ell=2$, (4) uses just $2D$ linear combinations of the first $3D$ powers of $y$. The only nontrivial coefficient is $-a$. For most $a$ every one of the $D$ log minima lies within $O(D\ln D)$ of $2qh$. For the first $2D$ consecutive powers the corresponding center is $qh$, by monic division and the shifted copies of $Q$. This realizes a factor of two in the [adaptive two-count experiment](two-subset-counts-after-arbitrary-deletions-and-a-tauberian-bound.md#choosing-the-linear-combinations-after-seeing-the-multiplier).

## The two orders

Write $O=\mathbb Z[y]$, $z=y^\ell$, $O'=\mathbb Z[z]$, and put

~~~math
             R(T)=T^{b\ell}-a,\qquad
             J=[O:O'],\qquad J_a=[O:O'+R(y)O].
~~~

These are additive indices. In particular $J_a$ divides both $J$ and $|\mathrm N(R(y))|$. We need only the crude bound

~~~math
                     \ln J\le \tfrac d2\ln d+(d-1)\ell H .            \tag{6}
~~~

Indeed the square of $J$ is the ratio of the absolute discriminants of the two power bases. The denominator is at least one. Use Hadamard on the conjugate rows of the Vandermonde for $z$, whose log measure is $\ell H$. All terms $R(y)$ are nonzero since $y$ is a unit and $a>1$.

### Most integer weights lose little in the index

Uniformly under our assumptions,

~~~math
                    \mathop{\mathrm{avg}}_a\ln J_a\ll d\ln D.           \tag{7}
~~~

To see this let $g(X)=\mathrm N(X-y^{b\ell})$, a monic integer polynomial of degree $d$ including any repetitions. For each prime $p_0$ dividing $J$, write $h=v_{p_0}(J)$. Then

~~~math
         v_{p_0}(J_a)\le\min(h,v_{p_0}(g(a))).
~~~

Factor $g$ over the algebraic closure of the local field, normalizing the valuation by $v_{p_0}(p_0)=1$. Its roots are integral. For one root $\xi$, the condition $v_{p_0}(a-\xi)>i-1$ selects at most one residue class modulo $p_0^i$ by subtraction. Sum for $1\le i\le h$ and over the $d$ roots. This overcounts truncated fractional valuations and gives

~~~math
           \mathop{\mathrm{avg}}_a v_{p_0}(J_a)
                    \le d/(p_0-1)+dh/D^{10}.
~~~

Now $\sum_{p_0\mid J}\ln(p_0)/(p_0-1)\ll\ln(2+\ln J)$. For example up to $X=2+\ln J$ sum $\lfloor X/p_0\rfloor\ln p_0\le\ln(\lfloor X\rfloor!)$ in aggregate, using $\lfloor X/p_0\rfloor\ge X/(2p_0)$. Larger primes cost at most $\ln J/(X-1)$. The second error after summation is $d\ln J/D^{10}$. Equation (6) proves (7).

## The shortest relation

Let $P$ be the minimal polynomial of $z$. Any relation reads

~~~math
              W(z)+R(y)V(y)=0,\qquad
                       \deg W\lt b,\qquad \deg V\lt d .
~~~

In a nonzero relation $W\ne0$. The following implication holds even without the degree bound on $V$.

~~~math
                 J_a W(Z)\in (P(Z),Z^b-a)\subset\mathbb Z[Z].        \tag{8}
~~~

Indeed $J_a$ kills the additive group $O/(O'+R(y)O)$, but (8) requires a little more care. Consider the natural homomorphism

~~~math
                  O'/R(y)O'\longrightarrow O/R(y)O.
~~~

These two finite groups have the same order $|\mathrm N(R(y))|$ by the determinant of multiplication by $R(y)=z^b-a$. Its cokernel has size $J_a$, hence so does its kernel. The class of $W(z)$ belongs to this kernel, so multiplication by $J_a$ kills it. This is (8).

Outside at most $2d$ choices of $a$ we have $|a-z_i^b|\ge1$ for every conjugate $z_i$ of $z$. For such $a$ and every $u$ with $u^b=a$,

~~~math
              |u-z_i|\ge\frac{\max(1,|z_i|)}{2b a}.
~~~

If $|z_i|^b>2a$, use $|a-z_i^b|\ge|z_i|^b/2$ and factor the difference of powers. Otherwise use $1\le|a-z_i^b|\le b|u-z_i|\max(|u|,|z_i|)^{b-1}$ and $\max(|u|,|z_i|)^b\le2a$. Consequently

~~~math
                    \min_{u^b=a}|P(u)|\ge e^{\ell H}(2ba)^{-d}.      \tag{9}
~~~

In $\mathbb Z[Z]/(Z^b-a)$ write $J_aW=P C$ by (8), with $C$ integral of degree below $b$. It is nonzero since $W$ is. Orthogonality of the $b$-th roots of unity gives

~~~math
       \frac1b\sum_{u^b=a}|C(u)|^2
                 =\sum_{j=0}^{b-1}|C_j|^2a^{2j/b}\ge1.
~~~

At some $u$, therefore, $`J_a b a\|W\|_\infty\ge |P(u)|`$. Equations (7), (9) and Markov's inequality give the lower estimate in (5) outside at most a fraction $\epsilon$ of the choices. Here $D$ is sufficiently large depending on $\epsilon$ to accommodate the $2d$ exceptional weights. For bounded $D$ increase the constant using $\ell H\le D^8$ and $\lambda_1\ge1$. This argument also proves the lower bound whenever $W\ne0$ and $V$ has arbitrary degree.

## Independent relations at the same size

For each $0\le j<b$ divide $Z^jP(Z)$ by $Z^b-a$ to obtain quotient $B_j$ and remainder $W_j$. Thus

~~~math
        W_j(z)+(z^b-a)B_j(z)=0.
~~~

It remains to express $B_j(z)$ in the first $d$ powers of $y$ without losing a further multiple of $\ell H$. Direct division by $Q$ with no control on cancellation would be costly.

Write $P(T^\ell)=Q(T)S(T)$. We claim

~~~math
                 \ln\|S\|_\infty
                         \le(\ell-1)H+O(d\ln D).
~~~

Dividing a polynomial of degree at most $n$ by a linear factor $T-\omega$ that divides it costs a factor at most $(n+1)/\max(1,|\omega|)$ in coefficient maximum norm. Use division from the leading end for $|\omega|\le1$ and from the constant end otherwise, summing the resulting geometric terms. Apply this to all $d$ roots of $Q$ with $n=\ell d$, using $`\|P\|_\infty\le 2^d e^{\ell H}`$. The denominators contribute exactly $e^H$.

Let $U_j$ be the remainder of $T^{\ell j}S(T)$ modulo $R(T)$. Then

~~~math
          Q(T)U_j(T)=W_j(T^\ell)+R(T)V_j(T),\qquad \deg V_j\lt d.
~~~

Indeed the congruence holds modulo $R$ and the degree of the left side is below $b\ell+d$. The two terms in this identity show $V_j(y)=B_j(z)$. Reducing monomials modulo $R$ multiplies their coefficients by at most $a^{1+d/b}$ in this calculation. Summing at most $b\ell+d\ell+1$ terms gives $`\ln\|U_j\|_\infty\le(\ell-1)H+O(d\ln D)`$. Thus $`\ln\|QU_j\|_\infty\le\ell H+O(d\ln D)`$. In dividing this last polynomial by $R$, there are at most $d$ quotient steps, each costing a factor at most $1+a$. This bounds both $`\|V_j\|_\infty`$ and $`\|W_j\|_\infty`$ by $\exp(\ell H+O(d\ln D))$.

The $W_j$ are linearly independent over $\mathbb Q$ since $P$ is invertible modulo $Z^b-a$ over $\mathbb Q$. Indeed $z$ is a unit while every root of $Z^b-a$ has a power equal to the integer $a>1$. These $b$ relations prove the upper bound in (5).

## Proof of the finite interval test

Take any pair satisfying (1). A monic irreducible factor of its polynomial vanishes at $x$ modulo $p$. Let $y$ be a root of this factor. It is a unit since the constant term is $\pm1$. Its degree $d$ is at most $D$ and Jensen and Parseval give

~~~math
                  H\le(D+1)\ln2+\tfrac12\ln(D+1)\le D .
~~~

It is nontorsion since a root of unity of order $v$ would have $v\ge N$ and $d=\varphi(v)\ge\sqrt{v/2}>D$. The [prime power argument](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#the-lower-estimate-at-each-prime) gives $[\mathbb Q(y^q):\mathbb Q]=d$ since $q>d+1$.

For every $m\le q$, a solution of (2) gives

~~~math
     w+(x^q-a)V(x)=0,\qquad
     0<|w|<2^m,\quad\deg V\lt D,\quad\|V\|_\infty<2^m .
~~~

It also vanishes at $y$. Otherwise its log absolute norm is at most

~~~math
         d\big(q\ln2+\ln(1+(a+1)D)\big)+(q+D)H
                        <(N-1)\ln2
~~~

and its norm is a nonzero multiple of $p$, impossible. Apply the lower bound just proved with $b=1,\ell=q$, using its arbitrary-degree version for $V$. For at least nine tenths of the choices any hit through depth $q$ has

~~~math
                          m\ln2\ge qH-O(D\ln D).
~~~

A truncated answer $q$ automatically gives $q\ln2\ge qh_D$, since already the quadratic unit gives $h_D\le\ln((1+\sqrt5)/2)$. This proves the lower estimate of (3).

Take instead a unit realizing $h_D$, with minimal polynomial $Q$. Its coefficients have magnitude at most $2^D e^{h_D}<2^{D+1}$, so (1) holds at every reduction. There is a reduction at an $N$-bit prime of the required order. The [degree-one prime estimate](one-near-minimum-with-all-root-degrees-and-a-moving-cutoff.md#the-prime-count-with-changing-field-and-modulus) for the trivial extension applies since the log absolute field discriminant is at most $d\ln d+2dh_D$ and $D\ln D=o(N)$. As there, excluding primes dividing norms of $y^i-1$ for $i<N$ costs only polynomially many primes.

For $b=1,\ell=q$ the upper construction now gives a relation with a nonzero integer $w$ for **every** allowed $a$, with both coefficient maxima at most $\exp(qh_D+O(D\ln D))$. These relations give (2) after reduction, through depth $q$ for all sufficiently large $D$. This proves (3) and both quantifier versions of the interval test by taking the infimum of $h_D$. In particular the same reducing prime and multiplier defeat all choices of $a$ if the proposed gap fails and $D$ is sufficiently large for the given $c$.

## The whole digit range in one prime cycle

For (4) write $S_m$ for the number of distinct sums with digits $0,\ldots,2^m-1$ and $A=m\ln2$. At every good weight in (5), simultaneously for every $m\ge1$,

~~~math
            \boxed{\displaystyle
             \ln S_m=d A+b\min(A,\ell H)+O_\epsilon(bd\ln D).}        \tag{10}
~~~

Indeed the number of lattice points in the difference box of radius $2^m-1$ lies between

~~~math
    \max(1,(2^m/(2b\lambda_b))^b)
        \quad\text{and}\quad
    (1+2^{m+1}/\lambda_1)^b
~~~

by integer combinations of independent vectors and packing, respectively. Its log differs from $(b+d)A-\ln S_m$ by at most $(b+d)\ln3$ by the [translate count](successive-minima-and-subset-counts-at-powers-of-algebraic-units.md#counting-sums-including-at-the-breakpoints). This proves (10).

At a reduction $y\mapsto x$ the same count holds whenever

~~~math
       d\big(A+\ln(b+(a+1)d)\big)+(b\ell+d)H<\ln p,
~~~

by the same norm argument. In particular with $b=d=D$, $\ell=2$, $y=\beta^q$ and $H=qh$ as above, take a prime of the prescribed size in the [two-count test](two-subset-counts-after-arbitrary-deletions-and-a-tauberian-bound.md#finite-tests) at which $\beta$ reduces to $x$ of order at least the bit length. Thus $y$ reduces to $x^q$ and the bound holds through depth $2q$. If $2h\le\ln2$, the [ordinary embedding bound](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#realizing-the-bound) gives the early collision, and (10) gives

~~~math
           F_j=D(jq\ln2-2qh)+O_\epsilon(D^2\ln D),\qquad
           U=2h+O_\epsilon((\ln D)/D)
~~~

for the two losses and the normalized ratio in that test. In particular $F_2-F_1=Dq\ln2+O_\epsilon(D^2\ln D)$ passes the cutoff at $k=D$. All coefficients of the chosen linear combinations are within its original bound $e^{D/100}$ for large $D$.

The multiplier $\ell$ on the relation rate in (5) comes with an exponent span of order $b\ell+d$. The lower rate still scales with $H$. Showing that (2) can always be avoided at some absolute positive fraction of $q$ is open.

## An arbitrary short list of weights

There is a stronger quantifier for the interval test. Restrict (1) to **reciprocal** polynomials. Fix $\eta>0$. For each eligible $p,x$ supply **any** list of $\lceil(1+\eta)D\rceil$ distinct integers from $[2,D^{10}+1]$. The list can even depend on the input. A uniform gap is equivalent to the existence of an absolute $0<c<1$ for which at least one integer on the supplied list makes (2) fail at depth $\lfloor cq\rfloor$, for every sufficiently large $D$ and every such input. The constant may depend on the fixed $\eta$.

More precisely, let $m_a$ be the truncated depth and $H$ the log measure of the factor used in lifting (1). Then the supplied list $\mathcal A$ satisfies

~~~math
 \boxed{\displaystyle
       \max_{a\in\mathcal A} \frac{m_a\ln2}{q}
          \ \ge\ \min\left(\ln2,\frac{2\eta}{1+2\eta}H\right)
                                      -O_\eta\left(\frac{D\ln D}{q}\right).}       \tag{11}
~~~

The proof accounts for the losses at all the tested integers together.

### A product bound on the index losses

Use $b=1$, $\ell=q$ and the two orders above. On the finite abelian group $C=O/O'$ let $Z$ denote multiplication by $z=y^q$. It is an automorphism since $z$ is a unit in both orders. The kernel $K_a$ of $Z-a$ has size $J_a$, since this is the order of the cokernel. **It is cyclic.** The map taking the class of $v$ to the class of $(z-a)v$ embeds $K_a$ in $O'/(z-a)O'$. The kernel is zero because $z-a\ne0$. The latter group is cyclic since $O'=\mathbb Z[z]$ and $z$ acts as the integer $a$ in the quotient.

Consider any finite ordered list of primitive integer pairs $(u_i,v_i)$ of distinct rational slopes. Suppose the kernels $K_i=\ker(v_i Z-u_i)$ on $C$ are cyclic. Then

~~~math
           \prod_i |K_i|
             \le J\prod_{i\lt j}|u_i v_j-u_j v_i| .                    \tag{12}
~~~

Indeed on adding $K_j$ to the sum of the previous groups, their intersection is killed by $\prod_{i<j}(v_iZ-u_i)$. On $K_j$, after multiplication by $v_j^{j-1}$, this endomorphism acts by the product of the corresponding integer determinants up to sign, numbering the groups from one. A subgroup of a cyclic group killed by a nonzero integer has size at most its absolute value. Multiply the successive orders of the sums using this bound and $|C|=J$.

For a reciprocal irreducible factor of (1), $y\mapsto y^{-1}$ induces an automorphism of the field preserving both orders and replacing $Z$ by $Z^{-1}$. It carries $K_a$ onto the kernel for $(u_i,v_i)=(1,a)$. Hence for any subset of $m$ tested integers we may use both $(a,1)$ and $(1,a)$ in (12), obtaining

~~~math
             \sum_a\ln J_a\le\tfrac12\ln J+O(m^2\ln D).             \tag{13}
~~~

For a nonreciprocal irreducible factor we have the same estimate with $\ln J$ in place of $\tfrac12\ln J$, using only $(a,1)$. In this case $2d\le D$ since its distinct reciprocal also divides the polynomial of (1).

### How many weights can be exceptional

Remove each listed $a$ within distance strictly less than $1/2$ of some conjugate of $z$. There is at most one such integer per conjugate, and in the reciprocal case at most one conjugate in each inverse pair can be this close to integers at least two. Thus we lose at most $D/2$ weights in either case. There remain $m\ge(1/2+\eta)D$ weights. For each of these, (9) with the separation $1/2$ costs just an additional factor $2^d$. Equations (6) and (13), or their nonreciprocal versions, show that among these remaining weights some $a$ satisfies

~~~math
                 \ln J_a\le \frac{D}{2m}qH+O_\eta(D\ln D).
~~~

At this weight every hit through depth $q$ satisfies $m_a\ln2\ge qH-\ln J_a-O(D\ln D)$ when $m_a$ is the actual first hit. Truncation at $q$ gives precisely (11).

Conversely, if the infimum of the log measures is zero, choose a unit attaining $h_D$. The polynomial in (1) can always be taken reciprocal for all sufficiently large $D$ by the [nonreciprocal lower bound used for degree records](coefficient-relations-beyond-one-expanding-pair.md#why-these-cases-suffice-at-strict-degree-records). The realization in Theorem 1 then gives a hit for **every** tested integer at depth $\lfloor cq\rfloor$, for every fixed $c>0$ and large $D$. Thus restricting (1) to reciprocal polynomials loses no possible obstruction to a uniform gap.

## Recovering the degree decreases from adversarial lists

Here the input polynomial in (1) may again be arbitrary. Let each eligible pair choose **any** $\lceil D(\ln D)^4\rceil$ distinct weights in the permitted range. Take the maximum truncated depth on its list, normalize by $\ln2/q$, then minimize over pairs. Denote this number by $u_D$. Even with this freedom,

~~~math
          h_D\left(1-O((\ln D)^{-4})\right)
               -O((\ln D)^5/D)
              \le u_D\le h_D+O((\ln D)/D).                           \tag{14}
~~~

Indeed in the preceding argument discard at most $D$ archimedean exceptions, and apply (12) with just $(a,1)$. For $m$ remaining weights we find one with $\ln J_a\le (D/m)qH+O(m\ln D)$. Use $H\ge h_D$ in the resulting lower bound, and the same all-weight realization for the upper bound.

Let $K_X(v)=(v/X)e^{-v/X}$, let $D_0$ be sufficiently large, and put

~~~math
       W(X)=\sum_{D\ge D_0} K_X(D)(u_D-u_{D+1}),\qquad
                 f(X)=\frac{(\ln\ln X)^3}{(\ln X)^4}.
~~~

Summation by parts in (14) gives

~~~math
         W(X)=\sum_{D\ge D_0} K_X(D)(h_D-h_{D+1})
                     +O((\ln X)^{-4}).
~~~

In fact indices through $\sqrt X$ contribute at most $O(X^{-1/2})$ to the error after summation by parts, since each weight difference is $O(1/X)$. On the remainder $|u_D-h_D|\ll(\ln X)^{-4}$ and the sum of absolute weight differences is bounded. This error is $o(f(X))$. Thus the [positive-measure Tauberian argument](one-early-binary-collision-and-one-prime-stride-at-every-degree.md#a-tauberian-conclusion-for-actual-intervals-of-degrees) gives

~~~math
 \begin{aligned}
    \inf_D h_D=0 &\ \Longrightarrow
                  \ \limsup_{X\to\infty}W(X)/f(X)\ge27/4,
    \\ W(X)/f(X)\to\nu<\infty
          &\ \Longrightarrow
     \ (u_D-u_{\lfloor\lambda D\rfloor})/f(D)\to\nu\ln\lambda
                             \qquad(\lambda>1).
 \end{aligned}
~~~

The second conclusion uses the pointwise error in (14) at both endpoints. The strict upper bound on the limsup sufficient for a gap remains open.
