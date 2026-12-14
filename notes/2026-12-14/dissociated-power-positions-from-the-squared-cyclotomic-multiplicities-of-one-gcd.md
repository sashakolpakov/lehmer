# Dissociated power positions from the squared cyclotomic multiplicities of one gcd

Take a prime $p$, a scalar $x$ of order at least $\lceil\log_2p\rceil$, and the original width $a=\lfloor\log_2\lceil\log_2p\rceil\rfloor$. Write $D_a(x)$ for the maximum size of a mask of the first $a$ positions on which all binary subsets have distinct sums. If there is no nonzero signed return in this width, $D_a(x)=a$. Otherwise form the monic gcd $G$ over $\mathbb F_p$ of all nonzero signed returns, including their multiplicities.

Take any positive $L$ and any nonnegative integers $k_q$ for $q\mid L$ such that
```math
                    \prod_{q\mid L}\overline{\Phi_q}^{\,k_q}\ \mid G .
```
Here $\Phi_q$ is the integer cyclotomic polynomial and the bar denotes reduction. Make a list $K_0\ge K_1\ge\cdots\ge K_{d-1}>0$ by repeating each positive $k_q$ exactly $\varphi(q)$ times. Its length $d$ is at most $L$. For $K\ge1$ set
```math
 m_K=\left\lfloor\frac{K+1}{2}\right\rfloor,\qquad
 b(K)=\max\!\left(K,1+\left\lfloor\frac{3m_K^2}{4}\right\rfloor\right).
```
At every sufficiently large original width, the following **one specified mask is dissociated**. In lane $r$ take the first $b(K_r)$ sites of $r,r+L,r+2L,\ldots$ that fit below $a$, stopping sooner if the lane is shorter. Thus
```math
 D_a(x)\ \ge\ \sum_{r=0}^{d-1}\min\!\left(b(K_r),
        \max\!\left(0,1+\left\lfloor\frac{a-1-r}{L}\right\rfloor\right)\right).
 \tag{1}
```
The full weighted subset test also passes on this mask. The modulus $L$ and chosen factors may vary freely with the input.

For example, suppose $q\le a$ is prime, $`\overline{\Phi_q}^{\,k}\mid G`$, and $k\ge\delta\sqrt{a/q}$ for a fixed $\delta>0$. Then (1) gives
```math
 \frac{D_a(x)}a\ \ge\ \frac{q-1}{q}\min\!\left(\frac12,\frac{3\delta^2}{16}\right).
 \tag{2}
```
Indeed each of the first $q-1$ lanes has at least $\lfloor a/q\rfloor\ge a/(2q)$ positions and $b(k)\ge3k^2/16$. The number of distinct ordinary sums is at least $2^{D_a(x)}$. At the scale $k\asymp\sqrt{a/q}$ with $q=o(a)$ this gives a positive fraction while the raw degree of this particular divisor is $O(\sqrt{aq})=o(a)$. The hypothesis asks about the multiplicity shared by *all actual returns*. It is stronger than high multiplicity in one exhibited relation. [Growth charged to the raw modular gcd degrees](how-much-each-modular-gcd-degree-adds-when-a-binary-power-list-doubles.md)

## Detecting a signed word by its first moments

Every nonzero signed polynomial on at most $b(K)$ consecutive sites has order of vanishing at one less than $K$. Divide out its initial power so the constant coefficient has absolute value one. The claim holds immediately for width at most $K$ by degree. For the other bound write $m=m_K$ and $N=\lfloor3m^2/4\rfloor$. If the actual degree is at most $N$ and the order of vanishing is at least $K$, its coefficients $c_j$ satisfy $\sum_{j=0}^N c_j R(j)=0$ for every polynomial $R$ of degree below $K$. This follows by using the binomial polynomials as a basis and taking derivatives at one.

When $N=0$ the constant coefficient already suffices. Otherwise set $\cos\theta=1-2j/N$ and use the square of the normalized Fejér kernel
```math
           R(j)=\left(\frac{\sin(m\theta/2)}
                              {m\sin(\theta/2)}\right)^4,\qquad R(0)=1.
```
The square of the sine quotient is a trigonometric polynomial in $\cos\theta$ of degree $m-1$, by the squared geometric sum. Hence $\deg R\le2m-2<K$. For $j\ge1$, $R(j)\le (N/(m^2j))^2$, since $\sin^2(\theta/2)=j/N$. The sum of these upper bounds is at most $(9/16)(\pi^2/6)<15/16$. Thus $\sum_{j\ge1}|c_jR(j)|<1=|c_0R(0)|$, contradicting the moment equation. Any independent improvement to the first width supporting a signed $K$-fold zero can replace $b(K)$ directly in (1).

## Reading the first surviving moment in each lane

First work over the integers. For a nonzero word difference on the proposed mask write
```math
                       W(T)=\sum_{r=0}^{d-1}T^r V_r(T^L).
```
Let $j$ be the minimum order at one of the nonzero $V_r$. Every row attaining this minimum has $K_r>j$ by the moment bound. Therefore these rows have indices below $d_j=\sum_{q:k_q>j}\varphi(q)$ by the specified sorting. Divide $W$ by $(T^L-1)^j$ and write $c_r$ for the coefficient of $(U-1)^j$ in $V_r(U)$. Evaluation at any $L$-th root of unity gives the value of $\sum_r c_r T^r$. This is a nonzero polynomial of degree below $d_j$. If $W$ were divisible by all the prescribed $\Phi_q^{k_q}$, the quotient would still vanish at every primitive $q$-th root with $k_q>j$ because the roots of $T^L-1$ are simple. The $d_j$ distinct roots would force the coefficient polynomial to vanish identically. This proves that no such nonzero $W$ can be a return.

The same reasoning applies to the original modular hypothesis. For a signed $W$ of width $a$ with $`\overline{\Phi_q}^{\,k_q}\mid\overline W`$, each integer Hasse derivative $W^{[j]}$ of order $j<k_q$ has reduction divisible by $\overline{\Phi_q}$ by the product rule. Hence $p$ divides its resultant with $\Phi_q$. If this resultant is nonzero, the product over the primitive roots has absolute value at most $(a2^a)^{\varphi(q)}\le(a2^a)^a$. At the original schedule this is below $p$ for all $a\ge6$, since $a^2+a\log_2a<2^a-1$ there and $p>2^{2^a-1}$. The integer resultant must therefore vanish. Irreducibility of $\Phi_q$ and the derivative test in characteristic zero give $\Phi_q^{k_q}\mid W$. This transfers (1), even when the complex torsion roots belong to a different factor from the one carrying $x$.

## A nonempty return gcd with a cubic zero at one

Take
```math
 Q=T^{10}+2T^9+3T^8+5T^7+6T^6+7T^5+6T^4+5T^3+3T^2+2T+1 .
```
It is irreducible and noncyclotomic. At a root of $Q$ the $32{,}768$ words of width 15 have $32{,}760$ different endpoints. The gcd of all their nonzero signed differences giving equality is exactly
```math
                         (T-1)^3(T+1)Q .
```
In the preceding sentence only differences within a common endpoint are taken. The displayed product itself is signed. The computation uses each first representative in a fiber: differences from it generate every other within-fiber difference by subtraction.

```gp
check(b)=if(!b,error("failed check"));
Q=x^10+2*x^9+3*x^8+5*x^7+6*x^6+7*x^5+6*x^4+5*x^3+3*x^2+2*x+1;
F=(x-1)^3*(x+1)*Q;
check(polisirreducible(Q) && !poliscyclo(Q) && vecmax(abs(Vec(F)))==1);
fibers=Map(); D=0;
{for(i=0,2^15-1,my(w=Polrev(vector(15,j,bittest(i,j-1))),v);
 if(mapisdefined(fibers,w%Q,&v),D=gcd(D,w-v),mapput(fibers,w%Q,w)));}
check(#fibers==32760 && D/pollead(D)==F);
```

There are examples at arbitrarily large original prime widths. For all sufficiently large primes $u$, a $u$-th root of a root $\alpha$ of $Q$ has full relative degree $u$. Indeed $\alpha$ fails to be a $u$-th power in its own field for all sufficiently large $u$, by the free unit group modulo torsion. The relative norm of an extension of degree $e<u$ containing a $u$-th root would give a $u$-th power equal to $\alpha^e$, and Bézout would make $\alpha$ a $u$-th power. At width $15u$ the $u$ residue lanes are independent over $\mathbb Q(\alpha)$. Every signed return in each lane is divisible by $F$, while $F(T^u)$ is itself a signed return. The full rational return gcd is therefore $F(T^u)$. The exact partition occurs at large-order marks of primes on the original schedule by realization in every sufficiently large dyad. At these marks the modular gcd is precisely $\overline{F(T^u)}$, by integral divisibility of every return and the return $F(T^u)$ itself. Thus the cubic factor can occur in a nonempty gcd throughout unbounded original widths. This example has large raw gcd degree. [Realizing a native partition in a prescribed dyad](../2026-12-13/realizing-the-worst-weighted-subset-masks-in-every-prime-dyad.md#one-prescribed-partition-at-the-actual-width)

Inequality (1) puts an upper bound on the usable squared multiplicities along a sequence with $D_a(x)=o(a)$. It supplies no lower bound forcing such multiplicities in every slow input. A uniform positive rate for all eligible marks remains open.
