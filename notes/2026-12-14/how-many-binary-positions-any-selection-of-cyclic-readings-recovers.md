# How many binary positions any selection of cyclic readings recovers

Let $\alpha$ be a nontorsion algebraic unit with reciprocal minimal polynomial $P$ of degree $d$, and assume $0<H=\ln M(P)\le\ln(6/5)$. Write $C_m(T)=\prod_{i=1}^d(T-\alpha_i^m)$, with $\alpha_i$ the conjugates. Choose integers $m\ge d$, $L\ge1$, with $\deg(\alpha^m)=d$, and put $N=Lm$.

**There exist $L$ pairwise coprime odd moduli $r_i>1$ and one integer $x$ such that any $t$ of the moduli preserve every binary equality through width $tm$.** More precisely, for every nonempty $`J\subseteq\{1,\ldots,L\}`$, with $t=|J|$, and every difference $W$ of two binary words of length $tm$,

~~~math
 W(\alpha)=0\quad\Longleftrightarrow\quad
 W(x)\equiv0\pmod{r_i}\text{ for all }i\in J.                         \tag{1}
~~~

Each reading satisfies $P(x)=0\bmod r_i$ and $x^m=b_i\bmod r_i$. The $b_i$ are different even integers from a single interval of length $4L$, all polynomially bounded in $N$. Uniformly in the inputs,

~~~math
        (2N)^d e^{mH}\lt r_i,\qquad \ln r_i=mH+O(d\ln(2N)).              \tag{2}
~~~

In particular the same family works for every deletion pattern, including those that leave only one reading. A reading recovers the value of the sum, so words with equal native sums remain identified. The construction and the selection of the $L$ moduli use integer arithmetic and do not require the prime factorization of any resultant.

## Constructing the moduli

Use $h=2L$ candidate offsets and a single polynomial

~~~math
       F(U)=\prod_{j=0}^{h-1} C_m(U+2j),\qquad D=dh.
~~~

Its roots $z_{ij}=\alpha_i^m-2j$ are distinct. Within an offset this is the degree hypothesis. If two conjugates $y,y'$ of $\alpha^m$ differed by a nonzero rational integer $k$, a Galois automorphism taking $y$ to $y'=y+k$ would take $y$ to $y+vk$ on its $`v`$th power, contrary to finite order.

For an even integer $b>0$, put $R_j=|C_m(b+2j)|$, $R=\prod_j R_j$. These integers are positive and odd. Form

~~~math
 g_j=\gcd(R_j,C_m'(b+2j)),\qquad u_j=R_j/\gcd(R_j,g_j^2),
 \qquad q_j=u_j/\gcd(u_j,R/R_j).
~~~

At a prime $\ell$ choose a valuation of the splitting field with $v(\ell)=1$. Write $S_j=\sum_i v(b-z_{ij})$, $M_j=\max_i v(b-z_{ij})$ and $S=\sum_j S_j$. The valuation of $u_j$ is $\max(0,2M_j-S_j)$. Indeed at a unique maximum the derivative term omitting that root has uniquely smallest valuation $S_j-M_j$. At a tie every derivative term has valuation at least $S_j/2$. Consequently

~~~math
      v_\ell(q_j)=\max(0,2M_j-S).
~~~

At most one $j$ can have positive valuation. Hence the $q_j$ are pairwise coprime, each divides $R_j$, and their product $q$ retains exactly the prime powers obtained by applying the same derivative rule once to $F$ at $b$. In particular the valuation lost in passing from $R$ to $q$ is at most $2(S-\max_j M_j)$.

At every retained prime power the unique winning root is fixed by the local Galois group. Its $\alpha_i$ supplies the scalar for the full retained power. One can compute a scalar modulo each $q_j>1$ without factoring. For the companion matrix $A$ of $P$ let $E_j=(b+2j)I-A^m$ and reduce the following rational number, in lowest terms, modulo $q_j$:

~~~math
               \frac{\mathop{\mathrm{tr}}(A\,\mathop{\mathrm{adj}}E_j)}
                    {\mathop{\mathrm{tr}}(\mathop{\mathrm{adj}}E_j)} .
~~~

Indeed $q_j$ divides $u_j$, for which the trace quotient agrees locally with the winning root to the required precision. The denominator in lowest terms is a unit there. Combine the residues by the Chinese remainder theorem. [Proof of the trace formula](one-odd-cyclic-modulus-preserving-every-binary-equality.md#a-finite-test-for-obtaining-a-scalar-at-the-same-exponent)

## Making every retained modulus large enough

Take $B=16N$ and $S_0$ a power of two in $[(2N)^K,2(2N)^K)$, where $K$ is a sufficiently large absolute constant. Average over $b=S_0 k$ with $B<k\le2B$. Write $`\Delta=|\mathop{\mathrm{disc}}F|`$. Then

~~~math
 \frac1B\sum_b\ln(R/q)
 \le 2D\sum_{\ell\mid\Delta}\frac{\ln\ell}{\ell-1}
       +\frac{\ln\Delta}{B}
 \ll Ld\ln(2N).                                                       \tag{3}
~~~

For the first inequality, at each odd $\ell$ integrate over levels $s>0$ of the valuations $v(b-z_{ij})$. At a given level a cluster of size $a$ contributes $a-1$ to the number of hits beyond the first if the grid hits that cluster. This happens for at most $B/\ell^{\lceil s\rceil}+1$ grid points, since the step $S_0$ is invertible at $\ell$. For the first term sum $a-1$ over clusters to get at most $D$. For the remainder use $a-1\le\binom a2$ and integrate to get at most $v_\ell(\Delta)/2$. There is no loss at two or at primes outside $\Delta$. This proves the inequality by the preceding valuation bound. [Single-polynomial averaging calculation](one-odd-cyclic-modulus-preserving-every-binary-equality.md#the-average-loss-on-passing-to-a-scalar)

For the uniform estimate, $D=2Ld\le2N$ and $\ln M(F)\le2LmH+D\ln(1+4L)$ by the root product. Hadamard's inequality on the Vandermonde matrix gives $\ln\Delta\le D\ln D+2(D-1)\ln M(F)\ll DN\ln(2N)$. The sum over its prime divisors is at most $\ln\ln(3\Delta)+O(1)$, hence $O(\ln(2N))$. These bounds are independent of $K$.

Put $B_0=S_0B$. Discard grid points $b$ within $B_0/(32d)$ of any complex $\alpha_i^m$. At most $B/16+d<B/4$ points are discarded. For the remaining points every $a_j=b+2j$ is within $[B_0,3B_0]$ and at distance at least $B_0/(64d)$ from every $\alpha_i^m$, on taking $K$ large. For $|y|=|\alpha_i^m|>1$ this gives $|a_j-y|\ge|y|/(400d)$ by splitting at $|y|=6B_0$. For $|y|\le1$ one has $|a_j-y|\ge B_0/2$. Reciprocity puts at least half the conjugates in the latter range. Thus all the offsets at a remaining grid point satisfy

~~~math
  mH+\tfrac d2\ln(B_0/2)-d\ln(400d)
   \ \le\ \ln R_j\ \le\ mH+d\ln(3B_0+1).
~~~

By (3), some remaining grid point has $\sum_j\ln(R_j/q_j)\le C Ld\ln(2N)$ for an absolute $C$ independent of the dilation $K$. At least $L$ candidates there lose at most $2C d\ln(2N)$ apiece. Choose $K$ once so that every one of these $q_j$ exceeds $`V=(2N)^d\|C_m\|_2`$. Indeed $`e^{mH}\le\|C_m\|_2\le 2^d e^{mH}`$ by Jensen, Parseval and the root product. The upper estimate on $R_j$ now gives (2). For an entirely integer search one may double $S_0$ starting at two, testing $`q_j^2>(2N)^{2d}\|C_m\|_2^2`$ until a grid produces $L$ passing offsets. A successful scale occurs by $S_0\le 2(2N)^K$.

Take any $t$ of the passing moduli. A signed word $W$ at width $tm$ with $W(\alpha)\ne0$ satisfies

~~~math
  0<|\mathop{\mathrm{Res}}(P,W)|\le (tm)^d e^{(tm-1)H}
                  <\prod_{i\in J}r_i .
~~~

If all $t$ readings vanished, their coprime product would divide the nonzero resultant. Conversely, $W(\alpha)=0$ implies integral divisibility by $P$ and hence vanishing in every reading. This proves (1). It applies equally to the binary partition at any prime with $P(x_p)=0\bmod p$ and $p>N^d e^{(N-1)H}$, by the same argument at $p$.

## Counting the sums after deleting readings

Select any $t$ of the $L$ moduli. Read a fair binary word of width $um$, where $u\ge1$ is any integer, and let $Z$ be the resulting tuple of residues. Write $s=\min(u,t)$, $p_{\max}$ for its largest atom, and $Y$ for its number of distinct values. With natural logarithms,

~~~math
 sm\,I(H)\ \le\ -\ln p_{\max}\ \le\ {\mathsf H}(Z)
     \ \le\ \ln Y\ \le\ smH+O(sd\ln(2N)),                              \tag{4}
~~~

where $\mathsf H$ denotes Shannon entropy and
$I(H)=\tfrac12[(1+v)\ln(1+v)+(1-v)\ln(1-v)]$ with $v=\sqrt{1-e^{-2H}}$. The first $sm$ sites have exactly the native partition by (1). Their largest atom is at most $\exp(-smI(H))$ by the native binary estimate. Adding the independent remaining sites gives a mixture of translates and preserves this upper bound. [Native largest-atom inequality](how-the-finite-determinant-ratios-bound-every-binary-sum-fiber.md)

For the upper bound retain any $s$ of the selected readings. If $s=t$, they have at most the product of their moduli many possible values. If $s=u<t$, those $u$ readings already preserve the native partition through width $um$ by (1). Every other reading is a function of that native value. Thus the same product bound applies, and (2) proves (4). In particular for one shared block the joint entropy of arbitrarily many readings is at most $mH+O(d\ln(2N))$.

At quadratic width take $L=\lfloor d/(\ln(3d))^5\rfloor$ for sufficiently large $d$ and take the first prime $m\ge\lceil d^2/L\rceil$. Then $N=(1+o(1))d^2$, $m\sim d(\ln(3d))^5$ by the prime number theorem, and all the preceding results apply to every polynomial in the stated class. Indeed any prime $m>d+1$ preserves degree. To see this put $K_0=\mathbb Q(\alpha^m)$ and $g=[\mathbb Q(\alpha):K_0]\le d$. The relative norm $\eta$ of $\alpha$ satisfies $\eta^m=(\alpha^m)^g$. Since $\gcd(g,m)=1$, Bézout gives an $`m`$th root $\gamma$ of $\alpha^m$ inside $K_0$. Then $\alpha/\gamma$ is an $`m`$th root of unity in $\mathbb Q(\alpha)$. A nontrivial one would have degree $m-1>d$, so $\alpha=\gamma$.

Voutier's bound $H\gg(\ln(3d))^{-3}$ now gives $d\ln(2N)=o(mH)$ uniformly. Along any hypothetical sequence with $H\to0$, one also has $I(H)/H\to1$. Consequently (4) determines the support, min-entropy and Shannon entropy to the same relative accuracy, simultaneously for every selection and block count. As the number of readings grows, one shared block still carries $(1+o(1))mH$ information. With $t$ independent blocks the same $t$ readings carry $(1+o(1))tmH$. A positive absolute lower bound per original position still requires control of $H$. [Voutier's degree bound](https://arxiv.org/abs/1211.3110)

## Exact example

Take $P=T^{10}+T^9-T^7-T^6-T^5-T^4-T^3+T+1$, $m=17$ and six offsets $540,542,\ldots,550$. All six pass the threshold $`204^{10}\|C_{17}\|_2`$. The prime $23$ is discarded from the individual moduli at the first and last offsets to make the readings coprime. Any three readings preserve the entire native partition at width $51$; all six do so at width $102$. The check uses exact integer inequalities for every word at once.

~~~gp
P=x^10+x^9-x^7-x^6-x^5-x^4-x^3+x+1; A=matcompanion(P); m=17;
C=charpoly(A^m); h=6; b=540; radii=vector(h,j,b+2*j-2);
E=vector(h,j,radii[j]*matid(10)-A^m); adj=vector(h,j,matadjoint(E[j]));
R=vector(h,j,abs(matdet(E[j]))); full=prod(j=1,h,R[j]);
u=vector(h,j,R[j]/gcd(R[j],gcd(R[j],trace(adj[j]))^2));
r=vector(h,j,u[j]/gcd(u[j],full/R[j]));
z=vector(h,j,Mod(trace(A*adj[j])/trace(adj[j]),r[j]));
if(vector(h,j,u[j]/r[j])!=[23,1,1,1,1,23],error("loss at shared prime"));
if(!polisirreducible(P) || poldisc(C)==0,error("degree"));
for(j=1,h,if(subst(P,x,z[j])!=0 || z[j]^m!=radii[j],error("scalar")));
for(j=1,h,for(k=1,j-1,if(gcd(r[j],r[k])!=1,error("coprimality"))));
if(vecmin(r)^2<=204^20*norml2(Vec(C)),error("norm certificate"));
~~~
