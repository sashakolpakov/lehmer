# Two Fourier coefficients of a level-31 form at the first drop

Fix a dyadic integer $m=2^j$, $j\ge0$. Write $e_m=2m-1$ and $e_{25m}=31e_m$. These are the Fourier coefficients of the weight-two Eisenstein series
~~~math
 E(z)=\frac{31E_2(31z)-E_2(z)}{24}
     =\frac54+\sum_{31\nmid d}\frac{d q^d}{1-q^d},
       \qquad q=e^{2\pi iz}.
~~~
Here and below divisor and Lambert sums use positive indices. For any two target coefficients $u_m,u_{25m}$ and prescribed constant term $5t/4$, the **exact best error** is
~~~math
 \inf_{\substack{F\in M_2(\Gamma_0(31))\\ {}[q^0]F=5t/4}}
       \max_{s\in\{m,25m\}}\frac{|u_s-[q^s]F|}{e_s}
     =\left|t-\frac{4u_m+u_{25m}}{35(2m-1)}\right|.                 \tag{1}
~~~
The character is trivial. The fitting form can be chosen independently at each $m$, with unrestricted cusp coefficients. Positivity of the weights makes the formula useful even for very inaccurate approximations. For the first-drop series, persistence gives zero error. After a drop the optimum tends to one, with an exact deficit proportional to $1/(2m-1)$ from some finite scale onward. For the logarithms of the unrestricted scores the same test gives the distance from $t$ to the infimum of the log measures.

## Why two observations suffice

The weight-two Eisenstein space at prime level 31 has dimension one. The cusp space consists of the two conjugates of one normalized newform $f$. Its displayed expansion gives $a_5=1$, $a_2=\beta$ and $a_4=\beta-1$, so $a_{25}=a_5^2-5=-4$ and $\beta^2-\beta-1=0$. Write each normalized form as $F=tE+f'$ with $f'$ cuspidal. Hecke multiplicativity and $5\nmid m$ give
~~~math
    [q^{25m}]f'=-4[q^m]f',\qquad
    [q^{25m}]F+4[q^m]F=35t e_m .                                     \tag{2}
~~~
[Weight-two Eisenstein dimension](https://wstein.org/books/modform/weight_two.html) · [Level-31 newform and its coefficients](https://www.lmfdb.org/ModularForm/GL2/Q/holomorphic/31/2/a/a/) · [Hecke relations](https://public.websites.umich.edu/asnowden/teaching/2013/679/L16.html)

The two normalized observations on $F$ thus have weighted mean $t$ with weights $4/35,31/35$. This gives the lower bound in (1). To attain it, we may prescribe $[q^m]f'$ arbitrarily. Indeed let $v,w$ be the roots of $X^2-\beta X+2$. If $a_{2^j}(f)=0$, the Hecke recurrence implies that $v/w$ is a root of unity (a repeated root instead gives $(j+1)v^j\ne0$). But $2+v/w+w/v=\beta^2/2$ would then be an algebraic integer, whereas its trace in $\mathbb Q(\sqrt5)$ is $3/2$. Hence $a_{2^j}(f)\ne0$. A multiple of $f$ can make the normalized residual at $m$ equal to its weighted mean. Equation (2) forces the same residual at $25m$, proving equality. One observation at $m$ alone can always be fitted exactly.

## The first-drop coefficients

For a monic minimal polynomial $P$ of a nontorsion algebraic unit let $P^{[k]}$ have the $k$th powers of its roots, with their multiplicities, and set $G_k=\min_P 2^{\deg P}\|P^{[k]}\|_1$. The norm sums the absolute coefficients. Select $d$ if $G_{64d^6}/1024$ is odd, and call the set $S$. The level 31 arises because the two quintic factors of the degree-ten benchmark modulo two have roots of order 31. If the benchmark continues to minimize the score at all dyadic widths from 64 then $S=\{d:31\nmid d\}$. If it loses, let $M$ be the least missing positive index prime to 31. All eligible indices below $M$ belong to $S$ and $S\subset[1,bM)$, where $b=(17/6)^{1/6}$. These are arithmetic facts about the minimum. [Arithmetic alternatives and proof of the cutoff](../2026-12-15/how-a-first-drop-changes-a-positive-fraction-of-the-modular-coefficients.md#from-one-missing-coefficient-to-a-finite-transition-interval)

Apply (1) with $t=1$ to the coefficients $u_s=\sum_{d\mid s,\ d\in S}d$ of the first-drop Lambert series, and write $D_m$ for the optimal error. The bound $0\le u_s\le e_s$ removes the absolute value. Persistence gives $D_m=0$ identically. After a drop put
~~~math
 C_S=5\sum_{2^i\in S}2^i+
        \sum_{5\cdot2^i\in S}5\cdot2^i+
        \sum_{25\cdot2^i\in S}25\cdot2^i ,
        \qquad i\ge0\text{ in each sum}.
~~~
Then for every dyadic $m\ge bM$ the divisor sums stabilize, giving the **exact** error
~~~math
                        D_m=1-\frac{C_S}{35(2m-1)}.                   \tag{3}
~~~
In particular, an independent construction that gives
$\limsup_{j\to\infty}2^j(1-D_{2^j})=\infty$ would already exclude every first drop. It suffices to construct fits on a subsequence with relative error $1-\omega(1/m)$. This accuracy is measured against the Eisenstein coefficients.

There is a uniform signal near the first omission. Take the smallest dyadic $m\ge bM/25$, allowing $m=1$. The term $25m$ is absent, so
~~~math
                  D_m\ge\frac{25m}{35(2m-1)}>\frac5{14}.             \tag{4}
~~~
For $bM\ge25$ this $m$ lies in $[bM/25,2bM/25)$, hence the first tested coefficient still equals the benchmark. At every earlier dyadic pair with $25m<M$ the optimum error is zero. This identifies the scale at which a drop must spoil a fit, without restricting the possible cusp form.

## Almost full separation at the scale of the first omission

For $M>31$, choose any prime $\ell\in[bM,2bM]$, which exists by Bertrand's postulate. Equation (2) also holds at $m=\ell$, with $e_\ell=\ell+1$, by multiplicativity. At the two indices $\ell,25\ell$, every divisor containing $\ell$ is absent, while $1,5,25$ are present. Both target coefficients divided by their respective Eisenstein coefficients are therefore exactly $1/(\ell+1)$. The convex average of the two readings of every fitting form is $t$. It follows that the minimum relative error with the benchmark constant term is **exactly** $\ell/(\ell+1)$ on this pair. The lower bound comes from the convex average and $F=E$ attains it.

One can dispense with the constant-term hypothesis as well. Use the four indices $1,25,\ell,25\ell$. At the first pair the target equals the benchmark, and at the second pair its two normalized readings both equal $1/(\ell+1)$. The two convex averages of any form equal the same number $t$. The optimal relative error over the entire unnormalized weight-two space is exactly
~~~math
                \frac{\ell}{2(\ell+1)}.
~~~
Indeed the lower bound is half the distance between the two observed averages. Multiplying $E$ by the midpoint attains it at all four indices. This proves a finite-scale separation even if every coefficient of the fitting form, including its constant term, is free.

## The value recovered from the unrestricted scores

Set $g_d=\log G_d$ and $h=\inf_P\log M(P)$. Take $u_s=\sum_{d\mid s,\ 31\nmid d}g_d$, the positive-index coefficients of the Lambert series of the logarithmic scores. Then
~~~math
 A_j=\frac{4u_{2^j}+u_{25\cdot2^j}}{35(2^{j+1}-1)}
                \quad\text{decreases to }h.                          \tag{5}
~~~
To prove the limit, one has $dh\le g_d\le d\log M(P)+2\deg(P)\log2$ for every fixed competitor $P$. Thus $g_d/d\to h$. Also $G_{2d}\le G_d^2$ by applying the coefficient one-norm product inequality to $P^{[d]}(T)P^{[d]}(-T)$ at a minimizer for $d$. Consequently each sequence $g_{v2^i}/(v2^i)$ decreases to $h$ for $v=1,5,25$. The quantity $A_j$ is the normalized average over $0\le i\le j$ with weights $2^i$ of
~~~math
 \frac17\frac{g_{2^i}}{2^i}
 +\frac17\frac{g_{5\cdot2^i}}{5\cdot2^i}
 +\frac57\frac{g_{25\cdot2^i}}{25\cdot2^i}.
~~~
The summands are decreasing and converge to $h$, which proves (5). [Coefficient and measure inequalities for the unrestricted scores](hecke-averages-of-the-unrestricted-score-series.md#the-coefficients-of-the-hecke-difference)

By (1), the limiting best error at constant term $5t/4$ is exactly $|t-h|$. For any $t>0$, fits with error at most $t-\eta$ for one fixed $\eta>0$ on an unbounded sequence would prove $h\ge\eta$. The missing step is to derive that margin from the minimizing polynomials. Modularity of the benchmark supplies the exact comparison and leaves that arithmetic estimate open.
