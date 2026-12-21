# Filling one gap in the active set at the first slope

## The second largest gap

Use the [first slope and its greatest-rank minimizer](the-first-slope-and-the-extra-factors-at-shorter-widths.md#a-power-saving-or-an-additional-nontorsion-factor) at a nontorsion algebraic unit $\alpha$ and width $n$. For the integer kernel $\Lambda_n$ on the powers starting at one, write

~~~math
 \begin{aligned}
 C_a(n)&=\min_{M\subseteq\Lambda_n}
     \{\ln\det M+a(n-\mathop{\mathrm{rank}} M)\},
 \\ t&=\min_{0\ne M\subseteq\Lambda_n}
                      \frac{\ln\det M}{\mathop{\mathrm{rank}}M}.
 \end{aligned}
~~~

Covolumes are Euclidean in the span, with $\det 0=1$. Let $M$ be the greatest-rank minimizer at $t$, $A$ the set of positions used by its rows, and $G$ the primitive gcd of the rows with positive leading coefficient. The gaps are the maximal intervals in $[0,n)\setminus A$. All positions are integers. Let $g_2$ be the second largest gap length, including ties and taking $g_2=0$ if there are fewer than two gaps.

**Theorem.** Along any sequence with $t\to0$ and $g_2=o(n)$,

~~~math
                  \boxed{\displaystyle C_{\sqrt t}(n)=nt+o(nt).}       \tag{1}
~~~

Equivalently the gap hypothesis allows, for every fixed $\epsilon>0$, at most one gap of length at least $\epsilon n$ eventually. The largest gap can occupy a fraction tending to one. The number of smaller gaps is unrestricted.

For a monic polynomial $P$ with unit constant coefficient use $d_P=\deg P$, $H_P=\ln M(P)$ for log Mahler measure, and $E_P(u)$ for the log covolume of its first $u$ coefficient shifts less $uH_P$. Write

~~~math
 D_P(a)=(a-d_P)H_P+E_P(a-d_P),\qquad a\ge d_P .
~~~

This is the log covolume of the lattice of all multiples of $P$ in width $a$. For $P=1$ these quantities vanish. At small $t$ the polynomial $G$ has the indicated end coefficients. Put $h=H_G$. In fact we prove

~~~math
                  E_G(n)=n(t-h)+o(nt).                               \tag{2}
~~~

Thus the fitting multiples of $G$ suffice for (1), even if an additional nontorsion factor occurs at a shorter width. The [general theorem](the-first-slope-on-an-arbitrary-set-of-active-positions.md#the-interval-theorem) removes the gap condition by keeping a bound after every merger.

## Taking enough shifts to leave at most two runs

Write $T$ for the polynomial variable and for the unit shift. Put

~~~math
     \lambda=\ln(1/t),\qquad
     L=\max\{g_2,\lceil n e^{-\sqrt\lambda}\rceil\},
        \qquad r=\lceil n e^{-2\sqrt\lambda}\rceil .
~~~

Thus $L=o(n)$, $r=o(L)$ and $tn=o(r)$ since $nt\ge1/2$ by the [active coordinate bound (3)](the-first-slope-and-the-extra-factors-at-shorter-widths.md#covolume-on-the-active-coordinates). Take

~~~math
 U_i=A+[0,i],\qquad
 N_i=\mathop{\mathrm{sat}}\left(\sum_{j=0}^i T^j M\right)
                \subseteq\mathbb Z^{U_i},\qquad
 k_i=|U_i|-\mathop{\mathrm{rank}}N_i ,
~~~

where saturation means intersection of the real span with the integer lattice. The cited proof gives

~~~math
    k_i\le 2t |U_i|,\qquad
    \ln\det N_i\le t\mathop{\mathrm{rank}}N_i .
~~~

In fact every rank-$`q`$ orthogonal quotient of $N_i$ by a primitive sublattice has covolume at most $e^{tq}$. Project the shifted copies of $M$ successively into the quotient and off the preceding images. Each rank increase costs at most $t$ times that increase in log covolume by the corresponding quotient property of $M$. Saturation can only decrease the projected covolume.

Choose $L\le i\le2L$ with $k_i=k_{i+1}$. The [short range of shifts argument](the-first-slope-and-the-extra-factors-at-shorter-widths.md#a-short-range-of-shifts-suffices) applies directly. Indeed $U_i$ has at most two runs for all $i\ge L$, and the two nonincreasing integer sequences of increments of $|U_i|$ and $\mathop{\mathrm{rank}}N_i$ can differ throughout $[L,2L]$ for only $O(tn+1)$ steps if they never agree there. This follows by splitting at changes of the first sequence and at changes of sign of their difference, and using $k_i=O(tn)$. Put

~~~math
      U=U_i,\quad m=|U|,\quad W=n+i,\quad k=k_i,\quad
      V=\mathbb Z^U/N_i,\quad D=\ln\det N_i .
~~~

Both endpoints are present and every run has length at least $L$. The [basis argument (4)](the-first-slope-and-the-extra-factors-at-shorter-widths.md#a-basis-argument-on-runs) gives $k\lambda\ll m(t-h)$ since $\lceil t^{-1/2}\rceil k=o(L)$ and the rational shift exists as at that link. In particular

~~~math
                         D\le mt,\qquad k=o(mt).                      \tag{3}
~~~

We record the integral version of the shift. The two embeddings from $U_i$ to $U_{i+1}$ induce isomorphisms

~~~math
                 V\longrightarrow\mathbb Z^{U_{i+1}}/N_{i+1}.
~~~

Indeed for either copy the omitted positions number at most two. Projection of $N_{i+1}$ onto them is full rank, since a unit vector in the orthogonal complement supported there would require the sum of squared complementary projections of those coordinate vectors to be at least one, whereas it is at most $4t$ by the active bound. The projected lattice has covolume at most $e^{2t}<2$ by the quotient property and contraction. Its integer index is one. This proves surjectivity of the indicated map, and equal rank and torsion freeness prove injectivity. Composing the shifted embedding with the inverse of the unshifted one gives a unimodular operator $B$ on $V$. If $a_j$ is the class of the coordinate at $j$, then $Ba_j=a_{j+1}$ whenever both sites are in the same run.

There is a surjection $\pi:V\to\mathbb Z[T]/G$ sending $a_j$ to $T^j$. Indeed $G$ divides all relations and $d_G\le k$ since the first $d_G$ positions are independent modulo $G$ if available, and the first run has length greater than $k$. The map intertwines $B$ with multiplication by $T$, since positions with a successor in the same run already span $V$ over $\mathbb Q$ by Cayley–Hamilton. The gcd of the rows of $N_i$ is exactly $G$ by the original rows and saturation.

We will use throughout the estimates [proved at double width in (6)](the-first-slope-and-the-extra-factors-at-shorter-widths.md#comparing-an-active-set-with-the-whole-interval),

~~~math
   0\lt h\le t,\qquad E_G(n)\le 2nt,\qquad
                nt\le D_G(n)+\sqrt t\,d_G .                           \tag{4}
~~~

For the last inequality use the fitting multiples as a trial and monotonicity in the threshold.

## Determinants of lists of columns

Use integral coordinates on $V$. For columns forming a matrix $P$ of full row rank in such coordinates let

~~~math
                   \mathcal D(P)=\tfrac12\ln\det(PP^*).
~~~

A zero-dimensional determinant contributes zero. By the kernel covolume formula, $\mathcal D$ is the log covolume of the integer kernel plus the log index of the image. This follows by projecting the integer lattice orthogonally off the kernel and using the Jacobian of $P$ on that complement. For the columns on $U$ we get precisely $D$ since they generate $V$.

If a first list spans a rational subspace, take its coordinates in the saturated lattice there and project a second list into the free quotient. The log determinant of the combined list is at least the sum of the two log determinants so obtained, when the combined list spans. Indeed retain in Cauchy–Binet all full minors using a basis from the first list and a complementary basis from the second. If a prefix is read in coordinates of its own image lattice, the corresponding assertion for **kernel** covolumes still holds. Enlarging the image lattice inside the old span only increases the old indices, as in the basis argument cited above.

In particular for an orbit of length $b$ with cyclic annihilator $P$ of degree $d_P\le b$ the log kernel covolume is $D_P(b)$. This follows by Gauss's lemma since the annihilator is monic integral. All cyclic polynomials below are characteristic polynomials of restrictions or quotients of a unimodular integer operator on rational invariant spaces. They are monic and have unit constant coefficient.

For widths we will use the [Tauberian comparison (7)–(8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error). For any $P$ of degree at most $k$ and $r/2\le a\le b\le 3n$ it gives

~~~math
       0\le E_P(b)-E_P(a)
         \ll d_P+\frac{1+\ln(b/a)}{\ln(a/d_P)}(E_P(a)+d_P)
         \ll d_P+\lambda^{-1/2} E_P(a).                              \tag{5}
~~~

Here $\ln(a/d_P)\gg\lambda$ and $\ln(b/a)=O(\sqrt\lambda)$. The degree-zero case is immediate. In particular $E_G(a)=E_G(n)+o(nt)$ throughout these widths by (3)–(4). If $U$ is one run, $\pi$ is an isomorphism. Indeed its source is cyclic and its annihilator divides all the rows of $N_i$, hence divides $G$. Thus $D=D_G(W)$ and (2) follows from (3)–(5).

## The two runs and the missing relation

Reverse positions if necessary so the longer run comes first. This replaces the operator by its inverse and the polynomials by their normalized reciprocals where appropriate. Reversal preserves covolumes, degrees and log measures. Write the runs as

~~~math
      [0,\ell_1),\quad [s,W),\qquad
      s=\ell_1+g,\quad W=m+g,\quad m=\ell_1+\ell_2,\quad
                       \ell_1\ge\ell_2\ge L .
~~~

Here $g$ is the remaining gap length. Put $b_1=a_0$, $b_2=a_s$. The two lists are the corresponding orbits of lengths $\ell_1,\ell_2$. In the following invariant spaces take rational spans.

Let $V_1$ be the cyclic span of $b_1$, with polynomial $J$. Its image modulo $G$ is all of the target, so $J=G K_1$. Let $R$ be the polynomial of the quotient by $V_1$, generated by the image of $b_2$. Let $K$ be the characteristic polynomial on $\ker\pi$. Then

~~~math
      J R=G K,\qquad K=K_1 R,\qquad a=H_{K_1}=H_J-h\ge0.              \tag{6}
~~~

Crucially $\ker\pi$ is generated over $\mathbb Q[T]$ by

~~~math
                          w=b_2-B^s b_1 .
~~~

Indeed quotienting by its cyclic span makes both lists part of a single orbit starting with $b_1$. The polynomial of that quotient divides every row of $N_i$, hence divides $G$. As $\pi$ still factors through the quotient, the polynomial must be $G$. This proves the claim, including multiplicities. In particular the annihilator of $w$ is $K$, even when $K_1$ is a proper divisor.

### Reading the longer run first

The log kernel covolume on the first run is $D_J(\ell_1)$. The first $r$ sites of the second run add at least $D_R(r)$ by projection modulo $V_1$ and the prefix determinant comparison. At this stage the columns span $V$ rationally, so every remaining site adds one rank of relations and costs at least $h$ by Jensen at the new leading position. Thus

~~~math
       D\ge D_J(\ell_1)+D_R(r)+(\ell_2-r)h .
~~~

In particular $H_J\le mt/(\ell_1-k)=O(t)$ and $E_J(\ell_1-d_J), E_R(r-d_R)\le mt$. By (3), (5) and $r=o(m)$ we obtain

~~~math
       mt\ge D\ge m h+\ell_1 a+E_J(r)+E_R(r)-o(mt).                  \tag{7}
~~~

The smaller error scale $o(mt)$ will matter if the two runs together occupy a vanishing fraction of the width.

### Extending the first run through an overlap

Adjoin to the original list the columns

~~~math
                B^j b_1,\qquad \ell_1\le j\lt s+r .
~~~

Let $D'$ denote $\mathcal D$ of the enlarged list. Its increase is at most the increase on extending the first run alone. Indeed adding a column $u$ in $V_1$ to a positive definite Gram matrix $Q$ increases $\mathcal D$ by $`\frac12\ln(1+u^*Q^{-1}u)`$. The quadratic form here is the minimum squared norm of coefficients representing $u$ by the old columns, so restricting to the first run can only increase it. The first run already generates its entire orbit lattice by the monic recurrence. Thus its image index is unchanged on extension, and (5) gives

~~~math
 \begin{aligned}
       D'&\le D+D_J(s+r)-D_J(\ell_1)
         \\ &\le mt+g(h+a)+o(nt).
 \end{aligned} \tag{8}
~~~

For a lower bound replace the last $r$ added columns by their differences from the corresponding original columns at matching positions. Up to sign they become $B^j w$, $0\le j<r$. These simultaneous column operations have operator norm at most two since they act on disjoint pairs. They can increase $\mathcal D$ by at most $k\ln 2=o(nt)$. Retain the difference columns and the original list. The former span $\ker\pi$ rationally and have log kernel covolume $D_K(r)$. The latter project to the powers modulo $G$ on $U$. Hence

~~~math
                D'\ge D_K(r)+D_G(U)-o(nt),                           \tag{9}
~~~

where $D_G(U)$ denotes the log kernel covolume of those powers. They generate their full lattice by the first positions.

To see the contribution from the entire width, retain the first and last $\ell_2$ sites of $U$ in this projected list. Let $Q$ be the Gram matrix of the rows of the first block in integral coordinates modulo $G$, and $S$ multiplication by $T$ in those coordinates. The two blocks together give

~~~math
           Q+S^{W-\ell_2}Q(S^{W-\ell_2})^* .
~~~

After factoring out $Q$, half the log determinant gain is at least the sum of the positive log singular values of $Q^{-1/2}S^{W-\ell_2}Q^{1/2}$. This sum is at least $(W-\ell_2)h$ by comparing the norm and spectral radius on the exterior power of order equal to the number of expanding roots with multiplicity. Therefore

~~~math
        D_G(U)\ge D_G(\ell_2)+(W-\ell_2)h
                  =Wh+E_G(n)+o(nt).                                 \tag{10}
~~~

By (8)–(9), $E_K(r-d_K)\le D_K(r)=O(nt)$. Apply (5) to $K$ and combine (8)–(10) to get

~~~math
              E_G(n)+E_K(r)\le m(t-h)+g a+o(nt).                     \tag{11}
~~~

## Combining the angular costs

At width $r$ the relation (6) gives

~~~math
       \sqrt{E_G(n)}
          \le\sqrt{E_J(r)}+\sqrt{E_R(r)}+\sqrt{E_K(r)}
                                                    +o(\sqrt{nt}).    \tag{12}
~~~

Here are details to justify coefficient one even with repeated roots. For $P$ among $G,J,R,K$ let $f_P(x)=\ln|P(e^{2\pi i x})|-H_P$ on the normalized circle. Use the [variational formula (2)](../2026-12-18/removing-all-cyclotomic-factors-from-a-small-shift-volume.md#testing-a-quotient-of-coprime-polynomials) and the [estimate (6) on the saturated intervals](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#an-energy-gain-from-the-saturated-intervals). With $V_0(x)=-\ln|2\sin(\pi x)|$ and $`\mathcal E(\nu)=\int \nu(V_0*\nu)`$ these give densities $0\le\nu_P\le r+d_P$ of mass $d_P$ and nonnegative functions $q_P$ of mean $\bar q_P$ such that

~~~math
      -f_P= V_0*\nu_P+q_P-\bar q_P,\qquad
      r\bar q_P\ll (E_P(r)+d_P)/\ln(r/d_P)=o(nt),
      \qquad \mathcal E(\nu_P)=2E_P(r)+o(nt).
~~~

For a constant polynomial take both functions zero. All excesses here are $O(nt)$ as established above. Since $f_G=f_J+f_R-f_K$, put $\rho=\nu_G-\nu_J-\nu_R+\nu_K$. We have $`\|\rho\|_\infty=O(r)`$ and $`\|V_0*\rho\|_1\le2\sum_P\bar q_P=o(nt/r)`$. Hence $\mathcal E(\rho)=o(nt)$. The square root of the energy is a seminorm by its nonnegative Fourier representation. Its triangle inequality and (5) for $G$ give (12).

Take a subsequence along which all of the following bounded quantities converge and denote their limits by the same letters.

~~~math
 \begin{aligned}
       z&=g/W,\qquad x=1-h/t,\qquad y=a/t,
       \\ A_0&=E_G(n)/(Wt),\qquad B_0=E_K(r)/(Wt),\qquad
       C_0=(E_J(r)+E_R(r))/(Wt).
 \end{aligned}
~~~

By (7), including that estimate divided by $mt$ before taking limits, and by (11)–(12),

~~~math
 \begin{aligned}
         0\le y&\le 2x,\qquad 0\le C_0\le(1-z)(x-y/2),
         \\ A_0+B_0&\le (1-z)x+zy,\qquad
            \sqrt{A_0}\le\sqrt{B_0}+\sqrt{2C_0}.
 \end{aligned}
~~~

If $A_0>x$ then $0\le B_0<z(y-x)$, in particular $y>x$. Cauchy–Schwarz gives

~~~math
        \sqrt{A_0}\le\sqrt{z(y-x)}+\sqrt{(1-z)(2x-y)}
                     \le\sqrt{x},
~~~

a contradiction. Thus $A_0\le x$ even for $z=1$. Conversely (4) gives $A_0\ge x$ as $W/n\to1$ and $d_G=O(nt)$. This proves (2) on every subsequence. Finally

~~~math
      nt=C_t(n)\le C_{\sqrt t}(n)\le D_G(n)+\sqrt t\,d_G
          \le nh+E_G(n)+o(nt),
~~~

which proves (1). In particular a fixed positive relative discrepancy along a sequence would require **two disjoint gaps**, each of length at least a fixed fraction of the full width on that sequence.
