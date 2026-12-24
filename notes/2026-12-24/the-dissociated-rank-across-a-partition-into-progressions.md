# The dissociated rank across a partition into progressions

## One loss for all progressions together

Let $p>2^{n-1}$ be prime and let $x$ have multiplicative order at least $n$ modulo $p$. For an arbitrary multiplier $y$ write

~~~math
   A_m(y)=\sum_{j=0}^{m-1}\{0,y^j\},\qquad S_m(y)=\ln|A_m(y)|,
             \qquad T_m(y)=2S_m(y)-S_{2m}(y).
~~~

Let $`d_m(y)`$ be the greatest size of a subset of these positions on which the binary sums are all distinct. Write $`S=S_n(x)`$, $`T=T_n(x)`$, $`d=d_n(x)`$, $s=S/n$ and $L=\ln(1/s)$. For a divisor $q$ of $n$ write $m=n/q$ and

~~~math
                y=x^q,\qquad D=qS_m(y)-S\ge0 .
~~~

The nonnegativity follows by grouping the sites modulo $q$. We also allow $y=x$ with the same definitions of $m,D$, using consecutive groups of length $m$ instead.

**Theorem.** Uniformly for $s$ sufficiently small and $D\le S$,

~~~math
 \boxed{\displaystyle
   qd_m(y)\ln(4/3)\le d\ln2+D+
                O\left(\frac{2D+T}{L}\right).}                      \tag{1}
~~~

For consecutive groups and $q\ge2$ the error can be taken to be $O(D/L)$. There is an exact comparison below for arbitrary partitions, including unequal lengths and mixed strides.

In particular, put $E=D+(2D+T)/L$ for residue classes and $E=D$ for consecutive groups. A second estimate is

~~~math
              qd_m(y)\le 2d+O\left(\sqrt{dE}+E\right).
~~~

Thus $E=o(d)$ gives a factor $2+o(1)$ between the total of the local ranks and the global rank.

For example, suppose $d=o(S)$ along a sequence. Then $s\to0$ by the binary Sauer bound. Along **every** choice of the above subdivisions satisfying $D=o(S)$ one has

~~~math
                     d_m(y)=o(S_m(y)).                              \tag{2}
~~~

Consequently a constant lower bound on $`d_m(y)/S_m(y)`$ in even one such subdivision would exclude this sequence. For a chain of residue class subdivisions one can take $q$ to be the product of all the strides and apply (1) only at the end. There is no factor raised to the number of subdivisions. The same holds for successive subdivisions into consecutive groups. The existence of such a subdivision with a uniform rank bound remains open.

## A quantity comparable with the rank

For an arbitrary finite list of elements of an abelian group and a set $I$ of its positions let $`A_I`$ denote all its binary sums, put $`S_I=\ln|A_I|`$ and let $`d_I`$ be the largest dissociated size in $I$. Define

~~~math
 R_\lambda(I)=\max_{M\subseteq I}(S_M-\lambda |M|),
                 \qquad 0<\lambda<\ln2 .
~~~

Then

~~~math
 (\ln2-\lambda)d_I\le R_\lambda(I)\le
               -\ln(e^\lambda-1)\,d_I.                              \tag{3}
~~~

Indeed the lower bound uses a largest dissociated set. For the upper bound use [one binary representative per sum](../2026-12-13/how-many-dissociated-subsets-a-passing-weighted-mask-contains.md#counting-one-binary-representative-per-sum). With $z=e^\lambda-1\in(0,1)$ and $`b=|M|`$ this gives

~~~math
        |A_M|\le\sum_{j\le d_I}\binom bj
                  \le z^{-d_I}(1+z)^b.
~~~

## Combining the chosen subsets

Partition $I$ into any lists of positions $`I_i`$, and choose $`M_i\subseteq I_i`$ attaining the individual maxima. Put $`C_i=A_{M_i}`$. For arbitrary finite nonempty sets $`B_i`$ in the same group we have

~~~math
  0\le\sum_i R_\lambda(I_i)-R_\lambda(I)
               \le \sum_i\ln|B_i+C_i|-\ln\left|\sum_iB_i\right|.    \tag{4}
~~~

The first inequality follows by restricting a maximizer on $I$ to each part. For the other direction choose one representation $`b=(b_i)`$ of each element of $`\sum_i B_i`$. The map

~~~math
             (b,c)\longmapsto\left((b_i+c_i)_i,\sum_i c_i\right),
                          \qquad c\in\prod_i C_i
~~~

is injective. Subtracting the last coordinate from the sum of the others recovers $`\sum_i b_i`$, hence $b$, and then $c$. Counting gives

~~~math
    \left|\sum_i B_i\right|\prod_i|C_i|
                  \le\prod_i|B_i+C_i|\left|\sum_i C_i\right|.
~~~

Use the union of the chosen subsets in the maximum for $I$ to obtain (4).

For instance one may take $`B_i=A_{I_i\setminus M_i}`$, paying exactly $`\sum_i S_{I_i}-S_{I\setminus\bigcup_i M_i}`$ on the right. Taking $`B_i=A_{I_i}`$ gives the bound

~~~math
 \sum_i R_\lambda(I_i)-R_\lambda(I)
       \le \sum_i S_{I_i}-S_I+
                  \sum_i\ln\frac{|A_{I_i}+A_{I_i}|}{|A_{I_i}|}.       \tag{5}
~~~

The same partition into final parts can be used regardless of how the subsets were obtained.

## Estimating the cost at every stride

In the two equal-length subdivisions all parts are nonzero dilates of the same list. The right side of (5) is at most

~~~math
              D+q\ln\frac{|A_m(y)+A_m(y)|}{|A_m(y)|}.
~~~

The order of $y$ is at least $m$, and $p>2^{m-1}$. The rate $`S_m(y)/m`$ lies between $s$ and $2s$, so the [uniform binary doubling estimate (1)](../2026-12-23/binary-doubling-in-terms-of-the-ratio-of-two-logarithmic-rates.md#an-estimate-at-the-original-prime) bounds the last term by $`O(qT_m(y)/L)`$. In both subdivisions $`S_{2n}(x)\le qS_{2m}(y)`$ by grouping twice as many sites in the same manner. Hence

~~~math
                    qT_m(y)\le 2D+T .
~~~

For consecutive groups one also has $`D\ge\lfloor q/2\rfloor T_m(x)`$ by pairing neighboring groups. This proves the estimates in (1) by (3) with $\lambda=\ln(3/2)$. Finally $0\le T\le S$ and $`qS_m(y)=S+D`$, giving (2).

For the second estimate instead put $\lambda=\ln2-t$ with $`0<t\le1/4`$. Then $-\ln(e^\lambda-1)=2t+O(t^2)$, so (3) and (5) give

~~~math
            qd_m(y)\le (2+O(t))d+O(E/t).
~~~

Choose $t=\min(1/4,\sqrt{E/d})$ for $E>0$ and let $t$ decrease to zero for $E=0$.
