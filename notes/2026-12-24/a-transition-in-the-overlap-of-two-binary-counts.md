# A transition in the overlap of two binary counts

## The exponent to additive precision

Use the minimizers, omitted dyadic bands, and notation $`n,p,x,s,b,L,S_i,I,E_1`$ of [the two-stride test](two-equally-rare-binary-counts-at-different-strides.md#a-conditional-probability-in-one-prime-cycle). Thus $I$ is a uniform $b$-set of positions and $`E_1`$ requires at most $b/L$ bits in the binary sumset. Take any prime $q$ with $R=\ln q\to\infty$ and $R\le L$. Write

~~~math
     P=L+R,\qquad V\sim R/P,\qquad
     F=\{S_q(I)\le bV\ln 2\},\qquad
     X=\max\{1/V,R+\ln(R/L)\}.
~~~

**Theorem.** Under failure of uniform exponential growth, along all retained widths,

~~~math
 \boxed{\displaystyle
     b^{-1}\ln\Pr(F\mid E_1)=-R+\ln(L/X)+XV+o(1).}                    \tag{1}
~~~

This is an additive error per position even when $R$ is proportional to $L$. For the original cap $V=(1+R+\ln(P/L))/P$ and $R\sim a\sqrt L$ with $a>0$ fixed, it gives

~~~math
 b^{-1}\ln\Pr(F\mid E_1)
   =-R+\tfrac12\ln L+
     \begin{cases}
         1+\ln a,&a\le1,
         \\ a^2-\ln a,&a\ge1
     \end{cases}
     +o(1).
~~~

In particular at $R=\sqrt L+O(1)$ it suffices to prove, on the widths and with the alternatives of [test (2)](two-equally-rare-binary-counts-at-different-strides.md#a-conditional-probability-in-one-prime-cycle), the lower bound

~~~math
            \Pr(F\mid E_1)\ge
                 \left(\frac{e^{1+\eta}\sqrt L}{q}\right)^b
                \quad\text{for some fixed }\eta>0 .
~~~

The interval construction below attains this scale with $\eta=o(1)$. The fixed positive gain is open.

## Integrating one stride at a time

By the [field and prefix estimates](two-equally-rare-binary-counts-at-different-strides.md#applying-the-estimate-at-two-strides), the two lists lift to powers of units of log measures $H\sim s$ and $qH$, with all binary equalities preserved. Indeed $L\sim\ln(1/s)/24$ so that $qHL\to0$ still holds for $R\le L$, as required for the norm comparison. For $i=1,q$ and $m\le n$ we have

~~~math
  S_i([0,m))\le iHm+D,\qquad D=f\ln(4n)=o(b/L),
~~~

where $f$ is the field degree. Also $b/L\to\infty$. Write $`C_i(J)`$ for the binary collision probability in list $i$ on positions $J$.

We first use the [real moment estimate (1)](real-collision-moments-and-partial-binary-loss.md#all-real-powers) with arbitrary site weights $`0\le w_v\le z=o(1)`$. If $k\to\infty$ and $z\le(1-\epsilon)k iH$ for fixed $`0<\epsilon<1`$, then

~~~math
      \sum_J C_i(J)^k \prod_{v\in J}w_v
           \le \exp\left((1+o(1))2^{-k}\sum_v w_v\right).             \tag{2}
~~~

For $z>0$ retain the sites independently with probabilities $`w_v/z`$ and average the moment bound at $z$ over the retained lists. Its right side averages to

~~~math
       \prod_v \left(1+(w_v/z)
                         (\exp((1+o(1))z2^{-k})-1)\right),
~~~

which proves (2) uniformly. The case $z=0$ is immediate.

Let $`k_q`$ be real and $`k_1`$ integral, both tending to infinity. Assume

~~~math
      z=o(1),\qquad z\le(1-\epsilon)k_q qH,\qquad
        z2^{-k_q}\le(1-\epsilon)k_1H.
~~~

Then

~~~math
     \ln\sum_J z^{|J|} C_1(J)^{k_1} C_q(J)^{k_q}
           \le (1+o(1)) n z 2^{-k_1-k_q}.                           \tag{3}
~~~

In fact take $`k_1`$ independent uniform characters of the additive prime cycle and let $`Y_v`$ be the product of their factors $(1+\Re\chi(x^v))/2$ at $v$. Then $`0\le Y_v\le1`$ and $`\mathbb E\prod_{v\in J}Y_v=C_1(J)^{k_1}`$. Before averaging these characters use (2) on the other list with $`w_v=zY_v`$. The resulting integrand is bounded by

~~~math
       \exp(u\sum_v Y_v)\le\prod_v(1+(e^u-1)Y_v),\qquad
       u=(1+o(1))z2^{-k_q}.
~~~

Average and apply the first-list moment estimate at $e^u-1$ with slack $\epsilon/2$. This proves (3) without a lower bound on either fraction of columns.

## Upper estimate

Put $A=R+\ln(R/L)$, so $X=\max(1/V,A)$. Then $X\to\infty$, $X=O(L)$, $P-X\sim L$ and

~~~math
                        Xe^{R-X}\le(1+o(1))L.
~~~

For the last inequality, if $R=o(\sqrt L)$ then $X\sim L/R\gg R$ with $X/R\to\infty$. Otherwise along subsequences with $R$ at least a positive multiple of $\sqrt L$, use $A\sim R$, monotonicity of $u e^{-u}$ above one and $Ae^{R-A}=LA/R$.

Take $`k_q=X/\ln2`$, $`k_1=\lceil(P-X+3\ln L)/\ln2\rceil`$ and $`z=(1-2\epsilon)k_q qH`$ for fixed $`0<\epsilon<1/2`$. These choices meet (3) and give $`nz2^{-k_1-k_q}=o(b)`$. Since $`C_i(J)\ge e^{-S_i(J)}`$, retaining only the joint event among the $b$-sets yields by Stirling

~~~math
 \begin{aligned}
   b^{-1}\ln\Pr(E_1\cap F)
       &\le XV+k_1(\ln2)/L-1-\ln(nz/b)+o(1)
       \\ &=-P-\ln X+\ln(\ln2)+XV-\ln(1-2\epsilon)+o(1).
 \end{aligned}
~~~

Subtract the [first marginal](two-equally-rare-binary-counts-at-different-strides.md#matching-the-individual-exponents) $-L-\ln L+\ln(\ln2)+o(1)$ and let $\epsilon\downarrow0$.

## Matching nested intervals

Set

~~~math
     c=\frac{1-V}{X-1},\qquad t=V-c,\qquad 1-t=cX .
~~~

Here $t\ge0$ since $XV\ge1$, and $1-t$ is bounded below. Choose $\delta\to0$ slowly enough that $D L/b=o(\delta)$ and $cL/q=o(\delta)$. The latter is possible since $c=O(V)=O(R/L)$. Write

~~~math
    \lambda=t+\delta,\qquad
    u=(1-\lambda-\delta)/L,\qquad T=\max(t,u).
~~~

Use three consecutive intervals of lengths $`m_q,m_1-m_q,n-m_1`$, where

~~~math
    m_1=\left\lfloor\frac{\lambda b\ln2}{LH}\right\rfloor,\qquad
    m_q=\left\lfloor\frac{(V-T)b\ln2-D}{qH}\right\rfloor .
~~~

Select $\lfloor ub\rfloor$ sites in the last interval, $\lfloor(T-u)b\rfloor$ in the middle, and the rest in the first. The prefix estimates and the cost of at most one bit for each additional site give both desired caps. Indeed $\lambda+uL=1-\delta$ absorbs $D$ in the first cap, and the second has at most $Tb$ extra sites.

We have $V-T\sim c$. Indeed when $`t<u`$ we necessarily have $R=o(L)$ along such widths, since otherwise $X\sim R$ and $t$ stays bounded below on a subsequence. Thus $X=o(L)$ there and $u=O(1/L)=o(c)$. It follows that

~~~math
   m_q\sim c b\ln2/(qH),\qquad
   b=o(m_q),\qquad m_q=o(m_1),\qquad m_1=o(n).
~~~

Divide the product of the three binomial counts by $\binom nb$. By Stirling, after subtracting the first marginal, the log probability per position is

~~~math
 \begin{aligned}
    &(1-T)(-R+\ln(cL))+(T-u)\ln\lambda
             +u(L+\ln L-\ln(\ln2))
    \\ &\qquad -(1-T)\ln(1-T)-(T-u)\ln(T-u)-u\ln u+o(1),
 \end{aligned}
~~~

with $0\ln0=0$. Rounding costs $O(L/b)=o(1)$ in the interval terms. Replacing $T$ by $t$ in the first term costs $o(1)$ by the same observation when $`t<u`$. The two terms involving $(T-u)$ cancel to $o(1)$ since $0\le T-u\le\lambda$ and $\lambda-(T-u)=o(1)$. Also $uL=1-t+o(1)$. Thus the lower estimate becomes

~~~math
                (1-t)(1-R+\ln(L/X))+o(1).
~~~

Its difference from the right side of (1) is $t(R+\ln(X/L)-X)+o(1)$. If $t>0$ then $X=A$ and $X\sim R$, so this difference tends to zero. This proves (1).

## Keeping the two marginal probabilities equal

For $R$ proportional to $L$ the original second cap need not balance the marginals to additive precision. Throughout the range of (1),

~~~math
    b^{-1}\ln\Pr(F)
        =-(1-V)(P+\ln P-\ln(\ln2)+1)-V\ln V+o(1).                   \tag{4}
~~~

Indeed take $k\ln2=P+\ln(P/\ln2)-\ln V$ and $z=(1-\epsilon)kqH$ in the single-list moment bound. Now $nz2^{-k}/b=(1-\epsilon)V+o(1)$, so the upper estimate is $kV\ln2-1-\ln(nz/b)+(1-\epsilon)V+o(1)$. Let $\epsilon\downarrow0$. For the lower estimate put $`c_0=(1-V)/P`$ and take $`\lfloor(V-c_0)b\rfloor`$ positions outside the first $`\lfloor(c_0b\ln2-D)/(qH)\rfloor`$, putting all others inside. As above the prefix bound suffices. Stirling gives

~~~math
   (1-V+c_0)(-P+\ln(c_0\ln2))
                  -(1-V)\ln(1-V)-V\ln V+o(1),
~~~

which is (4).

To balance the two tests choose $V$ by setting the main term in (4) equal to $-L-\ln L+\ln(\ln2)$. The main term increases strictly on $(0,1)$, and the equation gives $V\sim R/P$ because its increase from zero is $V(P+O(\ln P))-V\ln V$ while the required increase is $R+O(1)$. At this cap (1) applies in either direction. In particular for $R/L\to a\in(0,1]$ the conditional exponent per position is $-(1+o(1))R/(1+a)$.
