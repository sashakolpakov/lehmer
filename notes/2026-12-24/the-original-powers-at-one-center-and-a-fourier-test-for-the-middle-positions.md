# The original powers at one center and a Fourier test for the middle positions

## An inverse linear bound at every prime

Let $p>2^{n-1}$ be prime, let $x$ have order at least $n$ modulo $p$, and put

~~~math
 A_j=\sum_{i=0}^{j-1}\{0,x^i\},\quad S_j=\ln|A_j|,\quad A=A_n,
 \quad S=S_n,\quad s=S/n,\quad L=\ln(1/s),\quad
 B=2S_{\lceil n/2\rceil}-S.
~~~

Write $R$ for the largest integer $k\ge0$ for which there exists $`c\in\mathbb F_p`$ with

~~~math
                  c+\left\{\sum_{i=0}^{n}a_i x^i:
                     a_i\in\mathbb Z,\ \sum_i|a_i|\le k\right\}
                            \subseteq A .
~~~

Set $R=\infty$ if $A$ is the whole group. The scale is fixed at one. In particular $R$ is at most the budget $K$ with [free choice of scale](simultaneous-signed-sums-at-every-prime-from-all-cuts-of-a-word.md#an-unweighted-lower-bound).

**Theorem.** For an absolute $`c_0>0`$, at every such input,

~~~math
                \boxed{\displaystyle
                   \ln |A|\ge\frac{c_0 n}{1+R}.}                      \tag{1}
~~~

The same lower bound holds with $K$ in the denominator. This improves the power $2+\epsilon$ in the earlier general estimate. That argument gives additional information about the number of possible scales.

Here is a stronger simultaneous form. Use $s$ sufficiently small. There is a set of centers $C\subseteq A$ with $`\ln|C|\ge S-O(B/L)`$. For every $c\in C$ we can represent

~~~math
                 c+\sum_{i=0}^{n}a_i x^i+Q(x)
                    =\sum_{i=0}^{n-1}\epsilon_i x^i,\qquad
                       \epsilon_i\in\{0,1\},                          \tag{2}
~~~

with arbitrary prescribed bits on any set $`J\subseteq\{0,\ldots,n-1\}`$. Here the integers $`a_i`$ and the prescription must satisfy

~~~math
                       |J|+\sum_i |a_i|\le c_1/s                     \tag{3}
~~~

for a sufficiently small absolute $`c_1>0`$. In addition, $Q$ can be any integer polynomial supported on the middle positions $`v\le i<n-v`$ with $v=\lfloor n/4\rfloor$, subject to either of

~~~math
 \begin{aligned}
             \|Q\|_\infty &\le c_1 nL/B,
             \\ (B/L)\|Q\|_1+\sqrt{Y}\,[|Q|]_{1/2}&\le c_1 n,\qquad
              Y=B\left(1+\frac{\ln(S/B)}L\right).
 \end{aligned}                                                       \tag{4}
~~~

Both norms use probability measure on the unit circle. For a function $f$ on that circle write $`[f]_{1/2}^2=\sum_{j\in\mathbb Z}|j||\widehat f(j)|^2`$. We have $`0<B\le S`$ at the rates in question. The initial real lift of each perturbation is independent of the prescriptions. The choices of all the data, including $J$, may be made after fixing the center.

In particular one can use any signed sum on the middle positions of total coefficient cost at most $`c_1 nL/B`$. At the edges (3) works even for $x^n$, which is outside the original word. Every target without prescriptions using at most half the budget in (3) has at least $`2^{\lfloor c_1/(2s)\rfloor}`$ distinct binary representations.

## Consecutive runs and arithmetic progressions

Take $t,b\ge1$ and $j$ such that the exponents of

~~~math
                     Q(T)=kT^j\sum_{i=0}^{t-1}T^{bi}
~~~

are in the middle positions. The second test in (4) permits every integer $k$ with

~~~math
                |k|\left(\frac B L\ln(2t)+t\sqrt{bY}\right)
                                  \le c_2 n .                         \tag{5}
~~~

Indeed the absolute geometric sum is bounded by $`\min(t,1/(2\|b\theta\|_{\mathbb R/\mathbb Z}))`$ at $e^{2\pi\mathrm i\theta}$. Its integral is $O(\ln(2t))$. The seminorm cannot increase on taking absolute values. This follows by integrating the squared difference between two values divided by the squared chord length, with the Fourier formula obtained by orthogonality and the geometric sum. Remove the initial monomial before taking this seminorm. Its square is then at most $`\sum_{i<t}bi\le bt^2/2`$.

For example, at the [retained near-minima](../2026-12-23/an-upper-bound-on-doubling-at-the-retained-lengths.md#the-bounds) with $s\to0$, we have $B\ll S/\ln n$ by [the two losses (2)](../2026-12-23/the-loss-on-both-sides-of-a-retained-length.md#two-counts-from-the-same-multiplier). Since $Y\ll S$, a single set of centers works simultaneously for

~~~math
                  |k|\le c_3/s,\qquad bt^2\le ns                     \tag{6}
~~~

on all such middle progressions. A sharper range follows directly from (5). In particular when $bt^2\le n$, all $`|k|\le c_3/\sqrt{s}`$ are allowed. The first test in (4) also permits arbitrary middle coefficients with total absolute value up to $`c_3 L\ln n/s`$. Constants here may depend on the fixed tolerance in near-minimality.

These give sufficient tests for uniform exponential growth. For example, it would suffice at one minimizer per sufficiently large retained length of sufficiently small rate to prevent even one common translate in $A$ of all the progressions of sums with $bt^2\le n$ and $`|k|\le k_0`$ for some fixed $`k_0`$. These sums include zero. Proving this obstruction, or ruling out unbounded $R$ on such inputs by other means, remains open.

## Choosing the recurrence at a price proportional to the rate

For a monic integral polynomial $U$ with unit constant term put $`H_U=\ln M(U)`$. Write $`\mathcal T_U(w)`$ for the lattice of its integral multiples on $w$ sites, and $`E_U(j)`$ for log covolume of its first $j$ shifts minus $`jH_U`$. All lattice determinants are in their spans.

We need a monic integral polynomial $G$ with unit constant term, $G(x)=0\bmod p$, degree $D$, and an integer $m$ such that for a sufficiently small fixed $\delta>0$,

~~~math
 \begin{gathered}
   m\asymp B/s,\qquad  m\le\delta n,\qquad
   D\ll B/L,\qquad E_G(m-D)\ll B,
   \\ \ln\det U\ge-\lambda\,\mathop{\mathrm{rank}}U
                   \quad(U\subseteq\mathcal T_G(m)^\vee),
   \qquad
   \ln\frac{\det\mathcal T_G(w+1)}{\det\mathcal T_G(w)}
                      \le\lambda\quad(w\ge m),\qquad
   \lambda=C_0s .                                                     \tag{7}
 \end{gathered}
~~~

Here $`C_0`$ is a sufficiently large absolute constant chosen after $\delta$.

Use the [lift estimate (5) and the comparison at the half length](simultaneous-signed-sums-at-every-prime-from-all-cuts-of-a-word.md#charging-the-unused-positions) at $b=\lceil n/2\rceil$. With $`G_0`$ the ordinary gcd there, $`f=\deg G_0`$, we have

~~~math
           B\to\infty,\qquad fL+E_{G_0}(b)\ll B,\qquad
             H_{G_0}\le S_b/b\le2s .
~~~

There is a nontorsion irreducible factor $P$ of $`G_0`$ vanishing at $x$. Put $M=\lceil\delta B/(4s)\rceil$. For every width $M\le w\le 2M$ choose the greatest-rank minimizer of

~~~math
            \ln\det U+\lambda(w-\mathop{\mathrm{rank}}U),
                                 \qquad U\subseteq\mathcal T_P(w).
~~~

The trial $`\mathcal T_{G_0}(w)`$ costs $O(B)$ since $f=o(M)$ and $f\lambda=o(B)$. The implied constant is independent of $`C_0`$ for sufficiently small $s$. Hence the codimensions are at most $M/4$ by the choice of $`C_0`$. The [consecutive width argument](../2026-12-23/a-logarithmic-factor-between-power-loss-and-doubling.md#a-recurrence-at-a-fraction-of-the-available-length) supplies adjacent widths $m,m+1$ of equal codimension. At $m$ the optimizer consists of the fitting multiples of a primitive $G$ divisible by $P$, of degree $D$ equal to that codimension. Its log measure is $O(B/(m-D))=O(s)$ by Jensen, so both ends are units. The same argument gives the two lattice bounds in (7).

The complementary power matrix contains $\lfloor m/D\rfloor$ disjoint unimodular bases. Thus $`(D/2)\ln\lfloor m/D\rfloor\le\ln\det\mathcal T_G(m)\ll B`$ by the Minkowski determinant inequality on their Gram matrices. First $D\ll B$ since $D\le M/4$, then $\ln(m/D)\ge L-O(1)$, giving (7). At our longer width the [comparison of excesses (8)](../2026-12-18/a-tauberian-cutoff-for-the-angular-frequencies-of-the-gram-determinant.md#comparing-widths-with-no-accumulated-degree-error) gives

~~~math
      E_G(v-D)+D\ll B\,\frac{\ln((v-D)/D)}{\ln((m-D)/D)}
                            \ll Y.                                   \tag{8}
~~~

Here $v/m\ll S/B$ and $\ln((m-D)/D)\gg L$.

## The two ways to represent a power with small real coefficients

Let $`v_i`$ be the column for $T^i$ in the power basis modulo $G$, and $`V_w`$ the matrix on the first $w$ sites. For an interval $I$ use $`V_I`$ on its sites and $`M_I=V_IV_I^{\mathsf T}`$. First, the [endpoint determinant ratios](../2026-12-23/a-binary-grid-with-arbitrary-local-bit-prescriptions.md#choosing-the-polynomial-for-rounding) in (7) give, for $`|I|\ge 2m+1`$,

~~~math
                v_i^{\mathsf T} M_I^{-1}v_i\ll s
                 \quad\text{for }i\in I\text{ or either neighbor}.    \tag{9}
~~~

Indeed an outside neighbor costs at most $e^{2\lambda}-1$ by the determinant lemma and shift invariance. Each inside site is such a neighbor for a subinterval of length at least $m$. At $I=[0,n)$, Cauchy–Schwarz therefore bounds every entry of $`V_I^{\mathsf T}M_I^{-1}v_i`$ by $O(s)$ for $0\le i\le n$. This vector represents $`v_i`$.

For middle positions one can average over all offsets. Let $\Pi$ be the real orthogonal projector onto the row space of $`V_v`$. Form the Laurent polynomial

~~~math
               F(T)=\frac1v\sum_{a,b=0}^{v-1}\Pi_{ab}T^{a-b}.
~~~

Then

~~~math
       F=1\bmod G,\qquad 0\le F\le1\text{ on the circle},
               \qquad \int F=D/v.                                   \tag{10}
~~~

The first identity is in the real Laurent polynomial quotient. Indeed each column of $\Pi$ represents the same remainder as the corresponding coordinate vector since $`V_v\Pi=V_v`$. Shift back by the column index and average. The other statements are the projection inequality on a Fourier vector and the trace formula.

In particular $FQ$ is a real polynomial supported on the original $n$ positions representing the remainder of $Q$. Every coefficient is at most $`\int F|Q|`$ in magnitude. This is at most $`D\|Q\|_\infty/v`$, proving the real estimate for the first condition in (4).

## The Fourier estimate for the projector

For a continuous real-valued function $\phi$ on the circle,

~~~math
       \left|\int(vF-D)\phi\right|
                \ll\sqrt{E_G(v-D)+D}\,[\phi]_{1/2}.                  \tag{11}
~~~

Here and below all circle integrals use normalized measure. Put $u=v-D$, and let $\mathbb P$ be the probability law of $u$ points on the circle with density $`|\det(z_i^{j-1})_{i,j=1}^u|^2/u!`$. Tilt by $`W=\prod_i |G(z_i)|^2`$ and normalize, obtaining $\mathbb Q$. Its one-point intensity is $v(1-F)$.

To see this, multiply each row in the Vandermonde determinant by $`G(z_i)`$. The columns are evaluations of the $u$ shifts of $G$ in $v$ positions. Their coefficient span has orthogonal projector $I-\Pi$ by division by $G$. Change to orthonormal columns and absorb the constant into the normalization. Expanding the squared determinant and integrating out $u-1$ points gives the sum of squared moduli of those orthonormal functions as intensity. This equals $v(1-F)$ by (10).

Write $`D_u(a)`$ for the Toeplitz determinant of size $u$ of a symbol $a$. The same determinant expansion gives $`\mathbb E_{\mathbb P}\prod_i a(z_i)=D_u(a)`$. Jensen's inequality bounds the relative entropy by

~~~math
 \begin{aligned}
    {\rm Ent}(\mathbb Q\mid\mathbb P)
        &\le \ln\mathbb E_{\mathbb P}W^2-2\ln\mathbb E_{\mathbb P}W
        \\ &=\ln D_u(|G|^4)-2\ln D_u(|G|^2)
          \le 4(E_G(u)+D).
 \end{aligned}                                                       \tag{12}
~~~

For the last step let $`T_U(j)`$ denote the covolume of the first $j$ shifts of $U$. The first log determinant is $`2\ln T_{G^2}(u)`$. The [power estimate (5)](../2026-12-18/a-common-algebraic-lift-for-two-slow-power-readings-at-one-prime.md#raising-a-polynomial-and-changing-the-width) gives $`\ln T_{G^2}(2u)\le4\ln T_G(u)+2D`$. To keep the excess in (12), use monotonicity of $`E_{G^2}`$ itself, giving

~~~math
         E_{G^2}(u)\le E_{G^2}(2u)\le 4E_G(u)+2D.
~~~

The linear log measures cancel since $`H_{G^2}=2H_G`$.

For real $a$, the [finite strong Szegő inequality](../2026-12-18/a-positive-power-of-the-width-per-degree-in-ordinary-binary-growth.md#upper-and-lower-determinant-estimates), from [Simon, Theorem 1.1](https://arxiv.org/pdf/math/0402110#page=3), gives

~~~math
     \ln\mathbb E_{\mathbb P}\exp\left(a\sum_{i=1}^u\phi(z_i)\right)
          \le a u\int\phi+\tfrac12 a^2[\phi]_{1/2}^2 .
~~~

By Jensen after changing measure the left side is at least $a\int v(1-F)\phi-{\rm Ent}(\mathbb Q\mid\mathbb P)$. Optimize over both signs of $a$ to get (11). For a constant $\phi$ use (10) directly, and an infinite seminorm gives no constraint.

Applying (11) to $`|Q|`$ proves

~~~math
          \int F|Q|\le \frac Dv\|Q\|_1+
                        O\left(\frac{\sqrt Y}{n}[|Q|]_{1/2}\right).
~~~

Together with (10) this proves the real bound for both tests in (4). In particular if $Q$ occupies an interval of $h$ middle sites, then $`[|Q|]_{1/2}\le\sqrt h\,\|Q\|_2`$ by first shifting to $[0,h)$ and using the difference quotient. Thus any pattern of signs or zeros on such a block, multiplied by any integer $k$, is allowed when

~~~math
                |k|\left((B/L)\sqrt h+\sqrt Y\,h\right)\le c_4 n .
~~~

## Rounding with the same centers

Let $`V=V_n`$ and $Z=V[-1/2,1/2]^n$. There is an integral $y$ within $V[-0.005,0.005]^n$ of $V\mathbf1/2$. Indeed (9) gives squared column projections $O(s)$, so the [projected cell argument following (7)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#an-integer-center-and-the-passage-to-bits) gives sup norm cost $O(\sqrt{s})$.

Take $C$ to be the images at $x$ of the integral points of $y+0.01Z$. This evaluation is defined since $G(x)=0$ modulo $p$. Pack translates of $0.005Z$ with disjoint interiors centered at the binary readings modulo $G$. By volume there are at most $201^D$ translates. Take a maximal packing. Doubling the radii covers all the readings and each difference from a packing center is integral. After reduction, at most $201^D$ translates of $C$ cover $A$. Thus $`\ln|C|\ge S-O(D)`$. Inclusion in $A$ follows from the rounding below.

For a center in $C$ choose its integral representative. Add the integral remainders of the two perturbations in (2). By (9)–(11), taking $`c_1`$ small enough, the resulting vector has a real coefficient representation within $0.015$ of $\mathbf1/2$ in sup norm. We use the [shortened lattice argument (4)–(5)](../2026-12-23/a-binary-grid-with-arbitrary-local-bit-prescriptions.md#deleting-the-prescribed-sites) with the parameters in (7). Here are the required details.

* On every interval $I$ of length at least $2m+1$ the Gram matrix after deleting $J$ is at least $`M_I/2`$ by (9) and (3). On $[0,n)$ set the prescribed coefficients to their required values, correcting the resulting change $u'$ on the remaining sites by $`-V_{I\setminus J}^{\mathsf T}M_{I\setminus J}^{-1}u'`$. Its entries are $`O(s|J|)`$ by Cauchy–Schwarz and (9), including the bound on the deleted columns in the new metric. Thus the remaining real coefficients are within $0.02$ of $1/2$.
* On any starting interval $I$ of length $2m+1$, the dual determinant bound in (7) extends to this width by successive orthogonal quotients. The coordinate functionals at the $`l=|I\cap J|`$ deleted sites are independent on the relation span by the Gram comparison. Their determinant in the dual is at most one by projection and Hadamard, while the determinant of their saturation is at least $e^{-\lambda l}$. Since $`e^{\lambda l}<2`$ they are primitive together. Thus every integral target on the interval still has an integral lift on its free sites. The dual of the shortened relation lattice has every rank-$`h`$ determinant at least $e^{-\lambda(h+l)}$ by extending the functionals and adjoining the deleted coordinates as in the linked proof.
* For $h\ge1$ this is at least $e^{-10^{-5}h}$ by making $`C_0c_1`$ and $s$ small enough. Grow the interval from either end, omitting prescribed sites. Each free extension has a unit pivot by the integral lifting just proved and squared orthogonalized length at most $1+O(s)$ by the Gram comparison and (9). The [covering bound after deletion](../2026-12-23/a-binary-grid-with-arbitrary-local-bit-prescriptions.md#the-covering-estimate-after-deletion) therefore gives radius at most $1.47$ in ambient sup norm. In that proof the starting interval has trace at most $2h(2m+1)/n$ against any rank-$`h`$ projection, by averaging its location. It suffices to take $\delta$ sufficiently small in (7), by the [uniform covering estimate (3)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#a-covering-estimate).

After subtracting the prescribed terms the remaining integral target has both an integral lift and the real lift just constructed. Their difference belongs to the shortened relation span. Subtract a relation to make the integral lift within $1.47$ of the real one. Its entries are within $1.49$ of $1/2$ and hence are bits. This proves (2). Taking $Q=0$ and $J$ empty proves $`1+R\ge c_1/s`$ for small $s$. Decreasing the constant handles the complementary range, proving (1).

## Powers on both sides of the word

In fact (2) holds with the sum over all $i\in\mathbb Z$ of finite support, replacing (3) by

~~~math
             |J|+\sum_i |a_i| \exp\!\left(C_0 s
                   \mathop{\mathrm{dist}}(i,\{0,\ldots,n\})\right)
                                     \le c_1/s.                      \tag{13}
~~~

The same centers and the same tests on $Q$ work. Let $`T_*`$ denote multiplication by the variable modulo $G$, invertible over the integral lattice. For $M=VV^{\mathsf T}$ we have

~~~math
            T_*^{\pm1}M(T_*^{\pm1})^{\mathsf T}\preceq e^{2\lambda}M .
~~~

Indeed shifting the columns discards one and adds an outside neighbor of squared inverse Gram norm at most $e^{2\lambda}-1$. Thus in the $M^{-1}$ norm both shifts have operator norm at most $e^\lambda$. Start at $`v_n`$ on the right and $`v_0`$ on the left in (9). Cauchy–Schwarz gives the same real coefficient bound with the weight in (13). Negative powers are integral in this quotient by the unit constant term. The rounding proof is unchanged.

For instance the original budget of order $1/s$ remains valid up to constant factors throughout a further $\lfloor1/s\rfloor$ positions on each side. Even a single signed change of size one is allowed to distance $`\lfloor L/(2C_0s)\rfloor`$ on both sides for sufficiently small $s$. These are statements about the original binary sums at the same prime.

## A test with one specified integer at the middle

Let $`r_n`$ be the least positive integer $r$ with $r x^{\lfloor n/2\rfloor}\notin A-A$, using infinity if there is none. At every input,

~~~math
                   \boxed{\displaystyle
                 S\gg n\,\frac{\ln(2r_n)}{r_n}.}                      \tag{14}
~~~

We interpret the ratio at infinity as zero. Indeed take $Q=kT^{\lfloor n/2\rfloor}$ in (4) and subtract the reading at the center. For small $s$,

~~~math
                    r_n> c_1 nL/B\ge c_1 L/s .
~~~

Since $\ln(2t)/t$ decreases for $t\ge2$, this gives (14), and the complementary range follows with a smaller constant. One missing integer $r$ suffices to use $\ln(2r)/r$ on the right, since this ratio is equal at $1$ and $2$.

For any fixed $\delta'>0$, throughout $s\le(\ln n)^{-\delta'}$ and for sufficiently large $n$, one even has

~~~math
            S\gg_{\delta'} n
                       \left(\frac{\ln(2r_n)}{r_n}\right)^{3/4}.      \tag{15}
~~~

Indeed apply [the height estimate used in (13)](simultaneous-signed-sums-at-every-prime-from-all-cuts-of-a-word.md#the-number-of-distinct-heights) at budget $B$, width $m-D\asymp B/s$ and rate $s$. Its hypotheses follow from (7). In particular $`\lambda\ge H_G`$ by Jensen, and the comparison after removing cyclotomic factors follows from minimality since the remaining multiple still contains $P$. Thus $`D\ll_{\delta'}B s^{1/3}/L`$. The proof using (10) allows the monomial up to $c n/D$, so $`r_n\gg_{\delta'} L/s^{4/3}`$, proving (15).

The stronger denominator $B$ before inversion also gives a bound over all lengths at one input. Use $`n_i=2^i\le n`$, $`s_i'=S_{n_i}/n_i`$, and the first missing integer $`r_{n_i}`$ for each of these shorter words. For a sufficiently small absolute $\tau>0$,

~~~math
      \sum_{\substack{i\ge1,\ n_i\le n\\s_i'\le\tau}}
             \frac{\ln(1/s_i')}{r_{n_i}}\ll 1 .                       \tag{16}
~~~

Indeed each summand is bounded by a constant times $`s_{i-1}'-s_i'`$, and these differences are nonnegative by concatenation. The same bound holds with any weights in $[0,1]$, including Abel weights. This upper estimate leaves open a lower estimate along inputs of vanishing rate.

## Arbitrary orders and simultaneous readings

There is a version without a restriction on the prime size or the order. Let $T$ be an automorphism of an abelian group, $z$ a nonzero element, and use

~~~math
                     A=\sum_{i=0}^{n-1}\{0,T^i z\}.
~~~

Define $S,s,L,R$ as above using $T^i z$ in place of $x^i$, with $R=\infty$ for unbounded budgets. Then (1) holds with an absolute constant. For small $s$, (2)–(5), (13) and (14) hold **with $S$ replacing $B$** throughout, so $Y=S$. Here $Q$ acts by $Q(T)z$. This includes any prime and any nonzero multiplier at any positive length, and one binary word read at several multipliers together. For $z=0$ all readings are zero and the budget is unbounded.

There is also a finite $T$-invariant subgroup $H$ such that $C+H=C$. The group generated by the orbit modulo $H$ is annihilated by a monic integral $G$ with unit constant term and

~~~math
          \deg G\ll S/L,\qquad H_G\ll s,\qquad
          \deg G_{\rm nt}\ll S s^{1/3}/L,                            \tag{17}
~~~

where $`G_{\rm nt}`$ is the full product of nontorsion factors including repetitions. For a prime group this gives a dichotomy. Either all residues occur even with the allowed bits prescribed, or $G(x)=0\bmod p$.

To prove this let $`\Lambda_j`$ be the integral kernel of reading $j$ positions on the orbit. Set $M=\lceil\delta n/4\rceil$ and $`\lambda=C_0s`$ as in (7). At each $M\le w\le2M$ minimize the same objective as there, now in $`\Lambda_w`$. Its minimum is at most $48S$ by the [binary lattice inequality (1)](../2026-12-18/the-largest-binary-atom-and-the-size-of-the-support-in-any-abelian-group.md) since $\lambda\le\ln\sqrt2$. The codimension is at most $M/4$ for $`C_0`$ sufficiently large. Apply the [nesting and span argument](../2026-12-18/exact-lattice-profiles-on-every-mask-of-a-long-prime-field-word.md#the-minimizing-spans) through its real-span identity. Padding on either side preserves relations and a leading or trailing zero can be removed since $T$ is invertible. Thus at a tie $m,m+1$ the real span at $m$ consists of the fitting multiples of a primitive integral polynomial $G$ of degree $D$ equal to the codimension. Both endpoints are nonzero. Allow $G=1$ at $D=0$.

The optimizer is primitive in the kernel. For $i\ge m$ put

~~~math
                    L_i=\Lambda_i\cap\mathcal T_G(i).
~~~

Thus $`L_m`$ is the optimizer, of finite index in $`\mathcal T_G(m)`$. At either end its quotient by the kernel of that coordinate has length at most $`e^\lambda<2`$ by optimality. A generator has nonzero integral endpoint unchanged by orthogonalization. The endpoint therefore has modulus one. This gives an integral pivot at each end and also forces both ends of $G$ to be units by Gauss's lemma.

Shifting these pivots shows that $`L_{i+1}`$ projects onto the integers at the new site, with kernel the copy of $`L_i`$ on the previous interval. Its span is the full real span of the fitting multiples, by induction on dimension. Its orthogonal quotient length is still at most $e^\lambda$ by shifting the original pivot and its real correction. Optimality also gives the dual determinant bound in (7) for $`L_m`$. Since $`\ln\det\mathcal T_G(m)\le\ln\det L_m\le48S`$, the disjoint bases and Jensen give $D\ll S/L$, $`H_G\ll s`$ for $D>0$. Apply [the total nontorsion degree estimate (1)](the-total-nontorsion-degree-without-counting-heights.md#a-bound-for-the-entire-nontorsion-part) at width $m$ with budget $48S$ for (17). At $D=0$ these polynomial bounds are automatic.

The real arguments (8)–(11) use only the spans, the endpoint estimates and the upper bound on $`\ln\det\mathcal T_G(m)`$. In particular $`E_G(v-D)\ll S`$ since $v/m$ is bounded. At $D=0$ take the real remainder space to be zero. Use $`L_i`$ for the integral arguments, including deletion. The same dual and pivot estimates establish the hypotheses of the [nested lattice version after (6)](../2026-12-23/an-oblique-cube-on-the-rank-increases-of-a-relation-lattice.md#selecting-directions-using-rank-increases). For deletion the coordinate surjectivity on $`L_{2m+1}`$ at the prescribed sites follows by the same saturation index bound as above. Thus an integral vector can be cleared at these sites by a relation preserving both its remainder and its reading. Later free extensions have unit pivots because the full interval pivot can first be cleared on the deleted coordinates using relations in the preceding interval.

To keep track of the two maps, take $C$ to consist of the readings of **all** integral vectors of length $n$ whose remainder is in $y+0.01Z$. The center $y$ has an integral lift by monic division. In the packing argument add this fixed lift to the difference of two binary words near one another in remainder space. This gives the same covering of $A$ by translates of $C$. Every Laurent perturbation has an integral vector in the original $n$ positions with both its prescribed remainder and its original reading. Use the two pivots in $`L_m`$ to clear negative sites first, then sites at or beyond $n$, shifting the relation to each site. Clear prescribed sites as above after subtracting the required bits. The resulting integral vector and the real lift differ by an element of the real shortened span, so the rounding proves the desired assertions.

Finally take $H$ to be the subgroup generated by $T^iG(T)z$ over all integers $i$. The same pivot reduction identifies it with $`\mathcal T_G(n)/L_n`$, hence it is finite. Adding any of its representatives leaves the remainder unchanged, so $C+H=C$. In particular for $D=0$ the whole orbit subgroup is covered even after prescriptions.

### Several multipliers over one prime field

Take distinct nonzero $`x_1,\ldots,x_r`$ in $`\mathbb F_p`$ of orders at least $n$. Read each word at all of them, so that $T$ is diagonal and $z$ is the vector of ones. At small $s$ there is a set of at most $O(Ss^{1/3}/L)$ exceptional coordinates. At every center the other coordinates can be changed **arbitrarily and independently**, keeping the exceptional coordinates fixed, even after any allowed bit prescription. In particular

~~~math
           0\le r\ln p-S\ll (S s^{1/3}/L)\ln p .                     \tag{18}
~~~

Indeed $H$ is the coordinate space on the indices with $`G(x_j)\ne0`$, by Vandermonde interpolation on the orbit of $G(T)z$. No cyclotomic factor of $G$ can vanish at any $`x_j`$. Its order would have to be at least $n$, since the factor divides the corresponding polynomial $T^a-1$ for its order $a$. Then the rank $m-D$ lattice $`L_m`$ would annihilate $m$ distinct roots of unity. The [cycle estimate (2)](../2026-12-18/the-exact-lattice-cost-of-a-cycle-and-strict-increases-at-every-order.md#the-full-cycle) would give $`\ln\det L_m\ge(m-D)(\ln2)/3`$, impossible for small $s$. Thus all exceptional indices are zeros of $`G_{\rm nt}`$ modulo $p$. Its leading coefficient is one, so (17) bounds their number. The free coordinates alone give (18).

For a single prime cycle and a proper $A$, this argument identifies a nontorsion factor vanishing at $x$ when the order is at least $n$. It still permits a sequence of such factors of growing degree and vanishing log measure.

## One binary remainder as an obstruction

Here is an application using only one multiplier in the original prime group. Let $p$ be odd and $x\ne0\bmod p$, with no restriction on order or size. Take any irreducible $f$ of degree $`1\le r\le c_5 n`$ for a sufficiently small absolute $`c_5>0`$ over $`\mathbb F_2`$ with its variable of multiplicative order at least $n$ modulo $f$. For $`b\in\mathbb F_2[T]/(f)`$ put

~~~math
        A(b)=\left\{\sum_{i\lt n}\epsilon_i x^i:
            \epsilon_i\in\{0,1\},\quad
            \sum_{i\lt n}\epsilon_i T^i=b\bmod f\right\}.
~~~

Use $`S=\ln|A|`$ for the unrestricted count at $x$. Then

~~~math
      \boxed{\displaystyle
           \bigcap_b A(b)=\varnothing
             \quad\Longrightarrow\quad
           S\gg n\left(\frac r n\ln\frac{2n}r\right)^{3/4}.}          \tag{19}
~~~

The condition says that for each attainable prime residue, **one** binary remainder is missing. Which remainder is missing can depend on that residue. Taking $r$ a sufficiently small fixed positive fraction of $n$ gives an exponential bound. The same bound applies if there are just two disjoint sets $A(b)$ and $A(b')$.

Indeed take the joint readings in $`\mathbb F_p\oplus\mathbb F_2[T]/(f)`$ generated by $(1,1)$, with automorphism given by $x$ and the class of the variable. Their log count $S'$ is at most $S+r\ln2$. Put $u=S'/n$, $a=r/n$. Suppose first that $u$ is sufficiently small. If $G$ in (17) is nonzero modulo $f$ after reducing its coefficients modulo two, the second projection of $H$ is the entire field by irreducibility. Multiplication by $p$ kills the first component and fixes the second. Hence $H$ contains the entire second component, and any center supplies a residue in every $A(b)$. As in (18) no cyclotomic factor can vanish modulo $f$, since the order is at least $n$. Emptiness of the intersection therefore gives

~~~math
                      a\ll u^{4/3}/\ln(1/u).
~~~

If $u\ge\sqrt a$ then $u\gg (a\ln(2/a))^{3/4}$ directly. Otherwise use $\ln(1/u)\ge\tfrac12\ln(1/a)$ to obtain the same conclusion. Also $a=o(u)$ as $u\to0$, so $S/n\ge u-a\ln2\ge u/2$ at sufficiently small $u$.

For $u$ at least the fixed small threshold, choose $`c_5`$ so that $a\ln 2$ is at most half that threshold. Then $S/n$ is bounded below by a positive constant, which also proves (19).

In the other direction of the argument, when $u$ is small and $`r>C_6 S'u^{1/3}/\ln(1/u)`$ for a sufficiently large absolute $`C_6`$, the common residues can even be chosen to survive any assignment on up to $`c_1/u`$ prescribed positions. The set $C$ of centers in the joint reading is a union of full fibers over its first projection. The log size of that projection is at least $S'-r\ln2-O(S'/\ln(1/u))$.

Consequently, for odd primes of $n$ bits, an exponential growth proof could use a binary modulus of any sufficiently small fixed positive relative degree. It would suffice to find one admissible modulus at one minimizer per sufficiently large retained length of sufficiently small rate for which every prime residue misses some remainder. We do not establish such a choice.
