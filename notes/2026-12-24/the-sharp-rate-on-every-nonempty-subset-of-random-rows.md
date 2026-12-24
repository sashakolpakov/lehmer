# The sharp rate on every nonempty subset of random rows

## A statement in the original prime cycle

At bit length $n$ minimize

~~~math
        s=\frac1n\ln\left|\sum_{i=0}^{n-1}\{0,x^i\}\right|
~~~

over $n$-bit primes $p$ and multipliers $x$ of order at least $n$. Suppose uniform exponential growth fails. Use any minimizing pair at the [retained widths](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands), whose omitted dyadic bands have indices with finite sum of reciprocals. Thus $s\to0$. For a nonempty set of sites $J\subseteq[0,n)$ define

~~~math
       E_x(J)=-\ln\max_{z\in\mathbb F_p}
          \Pr\left\{\sum_{i\in J}B_i x^i=z\right\},\qquad
       S_J(x)=\ln\left|\sum_{i\in J}\{0,x^i\}\right|
~~~

with independent fair bits $`B_i`$. The following applies to **all** surviving subsets, even those of vanishing relative size.

Fix $`0<\gamma<1`$ and $`0<\xi<\min(1/3,1-\gamma)`$. Choose any odd prime $r$ in $[1/s,2/s]$, and put

~~~math
        q=r\left\lceil\frac{\exp(s^{-\xi})}{r}\right\rceil,\qquad
                            m=\lfloor q s^\gamma\rfloor .
~~~

Choose $m$ residue classes uniformly without replacement modulo $q$, and let $I$ be the union of their sites in $[0,n)$. Then with probability tending to one,

~~~math
 \boxed{\displaystyle
   \min_{\varnothing\ne J\subseteq I}\frac{E_x(J)}{|J|}
       \ \sim\ \min_{\varnothing\ne J\subseteq I}\frac{S_J(x)}{|J|}
       \ \sim\ s^{1-\gamma}.}                                       \tag{1}
~~~

The relative lower bound holds even for sets of just a few positions. The [earlier estimate for erasures](../2026-12-22/all-the-subsets-of-a-random-sample-of-residue-classes.md#erasures-after-the-rows-are-chosen) has an additive error measured in units of the full log count, and controls the relative rate on subsets occupying a fixed positive fraction of the sample. To remove the minimum size restriction we bound the codimension of the relations using a nonzero integer minor. This allows us to change the price in a lattice minimization before counting the small possible witnesses.

## A general sampling theorem

Let $\alpha$ be a nontorsion algebraic unit with $H=\ln M(\alpha)>0$. Let $1\le m\le q$ with $m\to\infty$. Put $v=qH/m$ and suppose that for an integer $1\le r\le q$,

~~~math
  v\to0,\qquad U=\ln M(\alpha^r)=rH,\qquad
     v\ln m=o(U),\qquad U=o(\ln(1/v)).
                                                                     \tag{2}
~~~

Allow all the parameters, including the unit, to vary. Sample a uniform $m$-set of labels in $[0,q)$. Use either of the following conventions.

* Each selected label supplies just the power at that position.
* If $r\mid q$, each selected label supplies its entire residue class modulo $q$, with arbitrary integer positions.

With probability tending to one over the sample, **every nonempty finite subset** $J$ of the supplied positions satisfies

~~~math
                         E_\alpha(J)\ge(1-o(1))v|J| .                \tag{3}
~~~

Here $`E_\alpha`$ uses equality of sums at the unit. The result passes to any reduction preserving those equalities on the positions tested. The single-position convention needs no divisibility hypothesis. In particular at the minimizing pairs in (1) one may sample $m$ individual sites uniformly from the $n$ positions if $w=ns/m\to0$ and $w\ln m\to0$. In this case both minimum rates in (1) are asymptotic to $w$.

We prove a stronger statement on the lattices of integral relations. Fix $`0<\epsilon<1/2`$, and put $u=(1-\epsilon)v$. Write

~~~math
 \Lambda_J=\left\{z\in\mathbb Z^J:\sum_{i\in J}z_i\alpha^i=0\right\},
 \qquad C_t(J)=\min_{M\subseteq\Lambda_J}
                 \big(\ln\det M+t(|J|-\mathop{\mathrm{rank}}M)\big)
~~~

for $t>0$, using covolume in the real span and $\det 0=1$. Except with probability at most $`\exp(-c_\epsilon U/v)`$ for all sufficiently large parameters, we have simultaneously

~~~math
                       C_u(J)=u|J|\qquad\text{for all such }J.         \tag{4}
~~~

This implies (3) by the [scalar Fourier inequality (3)](../2026-12-20/random-binary-masks-recover-the-lattice-cost-for-every-list.md#a-scalar-estimate-on-arbitrary-subsets) at auxiliary integer $\lfloor u^{-2}\rfloor$. The absolute bit factor at phase $\theta$ in radians is at most $\exp(-(1-\cos\theta)/4)$, and the Fourier parameter there is eventually below $1/4$. Thus $`E_\alpha(J)\ge(1-o(1))C_u(J)`$ uniformly. Take $\epsilon$ to zero sufficiently slowly.

## A nonzero minor bounds the cost of changing the price

On any finite set choose a greatest-rank optimizer $M$ for $`C_u`$. Write $N$ for the number of sites, $`d=N-\mathop{\mathrm{rank}}M`$ and $b$ for the number of inactive sites, those used by no vector of $M$. If $`2u<1`$, then

~~~math
             \boxed{\displaystyle
             d\le b+\frac{2uN}{\ln(1/(2u))}.}                         \tag{5}
~~~

In fact $\ln\det M\le u(N-d)$ by comparison with zero. For an active site $i$, let $`\ell_i`$ be the squared length of the projection of the $i$-th coordinate vector onto the real span of $M$. The kernel of this coordinate on $M$ has rank one less. The ratio of the two covolumes, that of $M$ divided by that of the kernel, is $`g_i/\sqrt{\ell_i}`$, where $`g_i\ge1`$ generates the coordinate image in $\mathbb Z$. Optimality gives $`g_i/\sqrt{\ell_i}\le e^u`$. Thus $`1-\ell_i\le 2u`$ on all active sites.

The integral lattice in the orthogonal complement has determinant at most $\det M$ by saturation and complementary minors. In a basis of this lattice some $d$-row minor has nonzero integer determinant. On orthonormalizing the columns, this minor therefore has absolute value at least $1/\det M$. By Hadamard it has absolute value at most $`(2u)^{(d-b)_+/2}`$, proving (5). For $U\ge u$ this yields

~~~math
              C_U\le N u\left(1+\frac{2U}{\ln(1/(2u))}\right)+Ub.    \tag{6}
~~~

The factor in parentheses tends to one in (2), even if $U$ is much larger than $u$.

## Reducing a violation to a small set of labels

Define a score on subsets of labels by $`f(A)=C_U(A)`$ in the first convention and by

~~~math
                 f(A)=\lim_{N\to\infty}
                 \frac{C_U(A+q[0,N))}{N}
~~~

in the second. Here $[0,N)$ denotes integer times. The limit exists by subadditivity. In both cases $f$ is nonnegative, increasing, submodular and zero on the empty set by the [lattice comparison](../2026-12-19/sampling-powers-by-successive-lattice-costs.md#lattice-comparisons). The comparison is valid at every price. In particular, deleting an active coordinate changes the trial covolume by the ratio $`g_i/\sqrt{\ell_i}\ge1`$ above and leaves the codimension unchanged. Deleting an inactive one saves the price. Submodularity follows by using the intersection and sum of two minimizing lattices on the intersection and union of the underlying sets, respectively.

Partition the labels by their residues modulo $r$. For every subset $G$ of a single group we have

~~~math
                              f(G)=U|G| .                             \tag{7}
~~~

Indeed after multiplication by a common nonzero scalar the powers used are all powers of $\alpha^r$. In the periodic convention we use $r\mid q$ here. Every rank-$`k`$ relation sublattice on such positions has log covolume at least $kU$. Translate to nonnegative powers and take an integer basis in echelon form with distinct increasing last positions. Each orthogonal residual polynomial is a real polynomial multiple of the minimal polynomial of $\alpha^r$ and retains its leading nonzero integer coefficient. Jensen and Parseval give length at least $e^U$, proving (7).

If (4) fails, choose a violating $J$ and take the active sites of its optimizer. The same lattice is a greatest-rank optimizer on those sites since all omitted sites are inactive. Write $A$ for the labels they occupy and $`h=|A|>0`$. We have

~~~math
              f(A)\le uh\left(1+\frac{2U}{\ln(1/(2u))}\right)
                         \le (1-\epsilon/2)vh .                       \tag{8}
~~~

For single positions use (6) directly. In the periodic case consider the rectangle with labels $A$ and $N$ consecutive times and apply (6) to its optimizer. It contains every fitting translate of the original optimizer by a multiple of $q$ by [nesting](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans). Thus all but $`O_J(1)`$ positions are active. Divide by $N$ and pass to the limit. This step permits the selected positions to vary from row to row with no bound on their diameter. In particular (7) and (8) give $h\ge U/v$.

## Counting possible failures at every size

Fix $h$ and assume (8). Set $\delta=\epsilon/8$. Starting at the empty set, add a label from $A$ whenever its marginal increase in $f$ exceeds $\delta U$. The final set $K$ of $k$ labels then satisfies

~~~math
    k\le vh/(\delta U),\qquad
    A\subseteq B_K=\{i:f(K\cup\{i\})-f(K)\le\delta U\}.
~~~

As in the [sampling argument with groups of labels](../2026-12-22/all-the-subsets-of-a-random-sample-of-residue-classes.md#a-small-set-that-determines-the-inexpensive-extensions), for each residue group $G$ we have

~~~math
  U|G\cap B_K|=f(G\cap B_K)
          \le f(K)+\delta U |G\cap B_K| .
~~~

The inequality uses submodularity. Sum over all $r$ groups and use $f(K)\le f(A)$ to get

~~~math
         \frac{|B_K|}{q}\le\frac{f(K)}{(1-\delta)qH}
                        \le(1-\epsilon/4)\frac{h}m .
~~~

View the uniform sample as an ordered draw. For each choice of $k$ slots expose their labels as $K$. Discard choices violating the bound on $f(K)$. Since $`K\subseteq B_K`$, the fraction of favorable labels among those remaining cannot exceed $`|B_K|/q`$. Thus the expected number of further hits in $`B_K`$ is at most $(1-\epsilon/4)h$. We need $h-k\ge(1-\epsilon/8)h$ hits for large enough parameters. The probability is at most $`\exp(-c_\epsilon h)`$ by the exponential moment bound for sampling without replacement. Explicitly the moment generating function at $t>0$ is at most $\exp((1-\epsilon/4)h(e^t-1))$ by expanding the product of factors $`1+(e^t-1)\mathbf1_{\rm hit}`$. The probability of hits at any specified positions is at most the corresponding power of the favorable fraction. Take $t$ sufficiently small in terms of $\epsilon$.

The slot choices over all allowable $k$ number at most

~~~math
             (m+1)^{1+vh/(\delta U)}=\exp(o(h)).
~~~

Here both $h\ge U/v$ and $v\ln m=o(U)$ matter. The same estimate holds all the way down to the smallest possible $h$. Sum the geometric bound over $h\ge U/v$ to obtain (4).

## Returning to the original prime

Under failure of uniform growth the [retained bands](linear-masks-throughout-almost-every-dyadic-band.md#choosing-the-exceptional-bands) give a unit $\alpha$ with $H\sim s$, $s\gg(\ln\ln n/\ln n)^3$ and the same binary equalities through length $n$. In particular every subset has the same probability masses, by padding outside that subset. The [index formula (7)](a-lower-bound-for-random-deletions-from-two-binary-counts.md#the-upper-bound-on-the-number-deleted) gives $\ln M(\alpha^r)=rH$ at every odd prime $r$. An odd prime in the stated interval exists for small $s$ by Bertrand's postulate.

For (1) we have $U\asymp1$, $\ln q\sim s^{-\xi}=o(\ln n)$ and $v\sim s^{1-\gamma}$. Consequently $v\ln m\to0$, proving (2). Apply (3) to the selected rows and restrict to $[0,n)$. Since $q=o(n)$, the whole selected set has size $(1+o(1))nm/q$ and

~~~math
                 \frac{S_I(x)}{|I|}\le\frac{ns}{|I|}
                                  \sim s^{1-\gamma}.
~~~

This proves both equivalents in (1). For individual sites use $q=n$ in (2) with the same choice of $r$, so $v\sim w$ and $U\asymp1$. The upper bound is now exactly $ns/m$.

These statements determine the worst rate after arbitrary deletions from the sample. They still allow $s\to0$. To prove uniform growth it would suffice, for example, to force a fixed relative shortfall in (1) with probability bounded away from zero at some minimizing pair on each sufficiently large band in a set of indices with divergent reciprocal sum, allowing alternatively an absolute positive lower bound on $s$. Such a shortfall has not been established.
