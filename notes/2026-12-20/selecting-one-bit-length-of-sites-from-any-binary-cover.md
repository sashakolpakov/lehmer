# Selecting one bit length of sites from any binary cover

## The selection bound

Let $p$ be an odd prime, $n=\lceil\log_2p\rceil$, and let a list of $m$ elements of the prime cycle have subset sums covering the cycle. In particular $m\ge n$. Put

~~~math
                         Z=\min(n,1+\ln(m/n)).
~~~

There are $n$ sites on which the sum of independent fair bits times the listed elements has largest atom at most

~~~math
                \boxed{\displaystyle
                   \exp\left(-c n\frac{\ln(2Z)}{Z}\right)}            \tag{1}
~~~

with an absolute $c>0$. The order of the exponent is sharp for unrestricted lists. Sites may have equal values, but no site is selected twice.

For ordinary powers put $N=\ln n$, $L=\ln N$, $J=\ln L$. If $`\mathop{\mathrm{ord}}_p(x)\ge2e^\gamma(\ln2)n`$ with Euler's constant $\gamma$, the [sparse coverage theorem](full-binary-coverage-on-a-short-list-of-sparse-power-windows.md) supplies $m=O(nL)$ positions. Hence for every sufficiently large prime and every such multiplier there are exactly $n$ distinct exponents in $[0,O(nN^6)]$ giving

~~~math
        -\ln\max_z\Pr\left(\sum_i \epsilon_i x^{a_i}=z\right)
                     \gg n\,\frac{\ln J}{J}.                         \tag{2}
~~~

The number of different sums is at least the reciprocal of the largest atom. The same conclusion holds in the remaining range $`n\le\mathop{\mathrm{ord}}_p(x)<2e^\gamma(\ln2)n`$, even on the first $n$ positions with a constant in place of $(\ln J)/J$, by the [cycle estimate](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#an-ordinary-prime-field-estimate-with-no-totient-condition). The selection in (2) may depend on $x$. The original question asks for a positive constant on the prescribed first $n$ positions.

## A greedy selection and its projections

For a set $I$ of sites use the integer relation kernel $\Lambda_I$ and the minimum

~~~math
     B(I)=\min_{M\subseteq\Lambda_I}
         \big(\ln\det M+(|I|-\mathop{\mathrm{rank}}M)\lambda\big),
                           \qquad \lambda=\ln\sqrt2 ,
~~~

where covolumes are in the spans and $\det0=1$. Write $M_I$ for the greatest-rank minimizer and $k_I$ for its codimension. We use the [inclusion property](../2026-12-18/retaining-the-lattice-cost-on-a-random-mask-of-the-ordinary-powers.md#what-deleting-one-coordinate-costs) that $M_I$ embeds into $M_{I'}$ under zero padding when $I\subseteq I'$, and monotonicity of $B$. By the [binary comparison (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) the negative log peak is at least $B(I)/48$ and log support is at most $2B(I)$.

If $Z=n$, take any $n$ nonzero sites. Coverage guarantees that many since $2^{n-1}<p$. Their support has at least $n+1$ points, since adding a nonzero translate enlarges every nonempty proper subset of the prime cycle. By the binary comparison the negative log peak is at least $\ln(n+1)/96$, proving (1) in this case. We henceforth have $Z=1+\ln(m/n)$.

Put $A=\max_{|I|\le n}B(I)$, which is positive by the covering assumption. If $A/n$ exceeds a small absolute constant, (1) follows by adding sites to a maximizing list, since convolving probability laws cannot increase the peak. Otherwise take $\delta=4A/n$, with $A/n$ sufficiently small that $\delta<\lambda$ and $3\delta<1/2$.

Start at the empty list and add a site whenever its addition increases $B$ by more than $\delta$ or decreases $k_I$. This procedure stops before reaching $n$ sites. Indeed among the first $n$ additions there would be at most $A/\delta=n/4$ increases of cost larger than $\delta$. A rise in $k_I$ can only be by one and costs exactly $\lambda$, since the minimizing lattice then keeps its rank and is unchanged. For this last assertion inclusion gives equal spans, and on the old coordinates both lattices are primitive in the same kernel. Thus at most $A/\lambda$ additions can decrease $k_I$. This gives fewer than $n$ additions.

Fix the stopping set $I$, write $M=M_I$ and let $P$ project off its span in $\mathbb R^I$. For each unused site $i$ the enlarged minimizer has rank exactly one greater. It uses the new coordinate, since otherwise its cost would be at least $B(I)+\lambda$. Its intersection with the old coordinate space therefore has the same rank as $M$ and equals $M$ by inclusion and primitivity in $\Lambda_I$. Choose a generator of the quotient with last coordinate $a_i>0$ and old coordinates $-b_i$. Orthogonal projection off $M$ gives

~~~math
              a_i^2+\|Pb_i\|^2\le e^{2\delta}
~~~

because the codimension stays the same. Hence $a_i=1$, so the unused element equals the integer combination $b_i$ of the selected ones, and $v_i=Pb_i$ has norm at most $\rho=\sqrt{3\delta}$. Here $e^{2\delta}-1\le3\delta$ in the chosen small range.

## Bounding the contribution of all unused sites

The lattice $M$ is saturated in $\mathbb Z^I$. Indeed its index in the saturation divides $p$ by primitivity in the kernel, while $\det M\le e^A<p$. Thus two integral vectors on $I$ with equal projection give equal group elements. The lattice $P\mathbb Z^I$ has covolume $1/\det M$ by completing a basis. Moreover **every** independent set of projected integer vectors has volume at least $1/\det M$, by appending their lifts to a basis of $M$ and using that a nonzero integer minor has modulus at least one.

Let $d$ be the dimension spanned by the $v_i$. Hadamard's inequality gives

~~~math
                e^{-A}\le\rho^d,\qquad
                d\ll A/\ln(n/A).
~~~

In this span the number of different unused readings is at most the number of projected lattice points of the zonotope $\sum_i[0,v_i]$. By the [projected cube count](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md#counting-the-projected-cube) it is at most

~~~math
                       2^d e^A\binom md\rho^d .
~~~

Indeed a spanning independent sublist gives a parallelepiped inside the zonotope. Pack its translates separately in each lattice coset of the sublattice it generates. They fit in twice the zonotope, and its original volume is at most $\binom md\rho^d$ by the sum of maximal minors. The lattice restricted to this span has covolume at least $e^{-A}$. The zero-dimensional case contributes just one reading.

The original list covers the prime cycle, and the selected sites contribute log support at most $2A$. Discarding $\rho^d$ gives

~~~math
  \ln p\le3A+d\ln(2\mathrm e m/d)
          \ll A\left(1+\frac{\ln(m/n)}{\ln(n/A)}\right).              \tag{3}
~~~

The term at $d=0$ is read as zero. For the last inequality use monotonicity in $d\le m$ and $\ln\ln(n/A)\le\ln(n/A)$. Since $\ln p\gg n$, if $A/n\le Z^{-1/2}$ and $Z\ge2$ then $\ln(n/A)\ge(\ln Z)/2$ and (3) forces $A/n\gg\ln(2Z)/Z$. The complementary cases follow directly or from (3) with bounded $Z$. This proves (1).

## Sharpness for general lists

For the prescribed $n,m$ choose $t=\min(n,1+\lfloor\log_2(m/n)\rfloor)$, so $t\asymp Z$. Split the $n$ binary places into $d=\lceil n/t\rceil$ consecutive groups of at most $t$ bits. For a group of $s$ bits beginning at place $i$, take $2^s-1$ copies of $2^i$ modulo a prime of bit length $n$. All integers from zero to $2^n-1$ are represented. The list uses at most $n2^{t-1}\le m$ entries since $2^s-1\le s2^{t-1}$. Fill any remaining sites by repeating values from the same groups. Any selection of $n$ sites, with $h_j$ chosen from group $j$, has log support at most

~~~math
       \sum_{j=1}^d\ln(1+h_j)\le d\ln(1+n/d)
                                \ll n\,\ln(2Z)/Z .
~~~

This upper bound also applies to the negative log peak. It shows the limitation of using only the number of sites and full coverage without the structure of a power sequence.
