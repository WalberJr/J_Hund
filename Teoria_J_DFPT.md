# Cálculo do parâmetro de Hund longitudinal por DFPT

**Nota técnica sobre a extensão experimental de `hp.x` para o Quantum ESPRESSO 7.5**

O método mede quanto a magnetização de um subespaço atômico muda quando se deslocam seus níveis de spin em sentidos opostos. A teoria do funcional da densidade perturbativa (DFPT) permite obter essa derivada no limite de campo infinitesimal. O cálculo compara a resposta dos elétrons a potencial induzido nulo com a resposta após a relaxação eletrônica autoconsistente.

O resultado por sítio $I$ é

$$
J_{\mathrm{long},I} =
\left[\Gamma^{-1}-\Gamma_0^{-1}\right]_{II},
\qquad
\Gamma_{IJ}=\left.\frac{\partial M^I}{\partial\beta_J}\right|_{\alpha}.
$$

A energia é expressa em eV. O índice $J$ em $\beta_J$ identifica o sítio perturbado. O símbolo $J_{\mathrm{long},I}$ designa a interação efetiva local extraída para o sítio $I$. Essa distinção é importante porque um campo aplicado em um sítio pode alterar as ocupações de vários outros.

**Domínio de aplicação.** A extensão implementa uma resposta estática, colinear e longitudinal. O eixo de quantização permanece fixo. O resultado depende do estado eletrônico de referência, do funcional, dos projetores e do conjunto de sítios incluídos na inversão. O parâmetro `hund_j` pertence à extensão experimental.

## 1. Subespaço local e variáveis conjugadas

Sejam $I,J$ sítios, $a,b$ orbitais locais e $\sigma$ o spin. Para projetores atômicos ou ortogonalizados $\phi^I_a$, o operador de sobreposição $S$ é a identidade no caso de norma conservada. Na representação usada pelo HP,

$$
P^I=\sum_a S|\phi_a^I\rangle\langle\phi_a^I|S,\qquad
n^{I\sigma}_{ab}=\sum_{\nu\mathbf k}w_{\nu\mathbf k\sigma}
\langle\phi_a^I|S|\psi_{\nu\mathbf k\sigma}\rangle
\langle\psi_{\nu\mathbf k\sigma}|S|\phi_b^I\rangle .
$$

Os pesos incluem ocupações e integração na zona de Brillouin. Defina $N^I_\sigma=\mathrm{Tr}\,n^{I\sigma}$, $N^I=N^I_\uparrow+N^I_\downarrow$ e $M^I=N^I_\uparrow-N^I_\downarrow$. Aqui $M$ é uma diferença de números de elétrons, sem fator de Bohr. O campo é um deslocamento energético orbital local,

$$
\delta H^\sigma=\sum_J(\alpha_J+s_\sigma\beta_J)P^J,\quad
s_\uparrow=+1,\quad s_\downarrow=-1 .
$$

O termo energético é $\sum_J(\alpha_J N^J+\beta_J M^J)$. Por isso o desdobramento entre spins é $2\beta$. Usar a separação inteira como variável independente alteraria a normalização da resposta. O sinal positivo para spin acima coincide com `Hubbard_beta` em `PW/src/v_of_rho.f90`.

### Projeção da resposta resolvida por spin

Se $R^{\sigma\sigma'}_{IJ}=\partial N^I_\sigma/\partial v^J_{\sigma'}$, a regra da cadeia fornece

$$
\Gamma_{IJ}=\sum_{\sigma\sigma'}s_\sigma
R^{\sigma\sigma'}_{IJ}s_{\sigma'}
=R^{\uparrow\uparrow}_{IJ}-R^{\uparrow\downarrow}_{IJ}
-R^{\downarrow\uparrow}_{IJ}+R^{\downarrow\downarrow}_{IJ}.
$$

O primeiro sinal de spin vem da definição de $M$. O segundo vem da perturbação aplicada. No código, eles aparecem em operações diferentes. A combinação acima é obtida diretamente, sem armazenar os quatro blocos em separado. Se a variável de campo fosse $\Delta=v_\uparrow-v_\downarrow=2\beta$, a derivada seria $\partial M/\partial\Delta=\Gamma/2$.

## 2. Resposta por DFPT

Uma perturbação localizada equivale à soma de perturbações periódicas monocromáticas. Cada componente conecta $\mathbf k$ a $\mathbf k+\mathbf q$. Para um isolante, a equação de Sternheimer pode ser escrita esquematicamente no subespaço desocupado como

$$
(H^\sigma_{\mathbf{k+q}}-\epsilon_{\nu\mathbf k\sigma} S_{\mathbf{k+q}})
|\Delta_{\mathbf q}\psi_{\nu\mathbf k\sigma}\rangle =
-Q^\dagger_{\mathbf{k+q},\sigma}
(\Delta_{\mathbf q}V^\sigma_\mathrm{ext}+\Delta_{\mathbf q}V^\sigma_\mathrm{Hxc})
|\psi_{\nu\mathbf k\sigma}\rangle .
$$

$Q$ remove o subespaço ocupado. A regularização, os termos de ocupação em metais e as particularidades dos projetores seguem o HP. A extensão muda somente o sinal do termo externo para spin abaixo. O potencial induzido continua sendo calculado a partir das duas densidades. A primeira iteração a potencial induzido nulo fornece a resposta independente. A convergência autoconsistente fornece a resposta blindada. O tratamento da variação do potencial Hubbard permanece o do HP (`exclude_hubbard=.TRUE.`).

### Construção do termo externo

Para cada vetor $\mathbf q$ e sítio perturbado $J$, o vetor gravado em `dvpsi` é a ação da derivada do potencial externo sobre o estado ocupado,

$$
|b_{\nu\mathbf k\sigma}^{J,\mathbf q}\rangle =
s_\sigma\sum_a S_{\mathbf{k+q}}|\phi^J_{a,\mathbf{k+q}}\rangle
\langle\phi^J_{a,\mathbf k}|S_{\mathbf k}|\psi_{\nu\mathbf k\sigma}\rangle .
$$

O sinal negativo global da equação de Sternheimer fica a cargo do solucionador. A extensão multiplica esse vetor por $-1$ apenas no canal de spin abaixo. Inverter também o potencial induzido mudaria o problema autoconsistente.

### Blindagem e reconstrução espacial

Na representação colinear, a variação do potencial de Hartree e troca-correlação tem a forma

$$
\delta V^\sigma_{\mathrm{Hxc}}(\mathbf r)=
\sum_{\sigma'}\int
\left[v_c(\mathbf r,\mathbf r')+
f^{\sigma\sigma'}_{\mathrm{xc}}(\mathbf r,\mathbf r')\right]
\delta\rho_{\sigma'}(\mathbf r')\,d\mathbf r'.
$$

Aqui $v_c$ é o núcleo coulombiano nas unidades do cálculo e $f_{\mathrm{xc}}^{\sigma\sigma'}=\delta V^\sigma_{\mathrm{xc}}/\delta\rho_{\sigma'}$. Se $\delta\rho_\uparrow=-\delta\rho_\downarrow$ ponto a ponto, a contribuição de Hartree se cancela. A troca-correlação ainda pode modificar a resposta de spin. Em uma referência polarizada também pode surgir uma variação líquida de carga.

A variação da ocupação vem de substituir cada um dos dois estados da projeção por sua variação, somando os termos e incluindo eventuais variações de ocupação. O HP soma as componentes com a fase da célula $\mathbf R$,

$$
\delta n(\mathbf R)=\frac{1}{N_q}\sum_{\mathbf q}
e^{i\mathbf q\cdot\mathbf R}\Delta_{\mathbf q}n .
$$

A malha determina uma supercélula virtual. O HP reconstrói colunas equivalentes e imagens. As respostas são convertidas de Ry inverso para eV inverso por divisão por `rytoev`. O modo J acompanha o módulo da mudança complexa de $\mathrm{Tr}(\Delta n^\uparrow-\Delta n^\downarrow)$ durante a convergência. A soma dos spins pode desaparecer mesmo quando a resposta magnética varia.

## 3. Curvaturas, sinal e inversão

Defina, com o outro campo externo constante,

$$
\chi_{IJ}=\frac{\partial N^I}{\partial\alpha_J},\qquad
\Gamma_{IJ}=\frac{\partial M^I}{\partial\beta_J}.
$$

O índice zero designa a resposta independente. Para uma variável projetada $x$ conjugada a $v$, a energia minimizada $W(v)$ satisfaz $\partial W/\partial v=x$. A transformada $F(x)=W(v)-v^Tx$ obedece $\partial F/\partial x=-v$, logo $F''=-R^{-1}$ com $R=\partial x/\partial v$. Subtrair a curvatura independente da blindada dá $K=R_0^{-1}-R^{-1}$. No canal de carga,

$$
U_I=(\chi_0^{-1}-\chi^{-1})_{II},\qquad
V_{IJ}=(\chi_0^{-1}-\chi^{-1})_{IJ}\quad (I\ne J).
$$

A convenção de troca favorece polarização para $J>0$, com contribuição quadrática local $-J(\delta M)^2/2$ na expansão da interação efetiva. Portanto,

$$
\boxed{J_{\mathrm{long},I}=(\Gamma^{-1}-\Gamma_0^{-1})_{II}} .
$$

Invertem-se as matrizes completas do canal, depois extrai-se a diagonal. Inverter cada elemento separadamente perde a resposta entre sítios. As entradas fora da diagonal desse canal não são publicadas como constantes de troca de Heisenberg. Não há valor absoluto de J nem ajuste automático de sinal.

### Exemplo numérico de inversão

No teste com dois sítios equivalentes e apenas o ponto $\mathbf q=0$, as matrizes em $\mathrm{eV}^{-1}$ foram, com arredondamento,

$$
\Gamma_0\simeq
\begin{pmatrix}-0.462263&0.389543\\0.389543&-0.462263\end{pmatrix},
\qquad
\Gamma\simeq
\begin{pmatrix}-0.613681&0.538203\\0.538203&-0.613681\end{pmatrix}.
$$

Para uma matriz de diagonal $a$ e termos fora da diagonal $b$, a diagonal da inversa é $a/(a^2-b^2)$. Aplicando essa expressão às duas matrizes e subtraindo as diagonais das inversas, obtém-se aproximadamente $0{,}4042$ eV. A resposta do segundo sítio entra pelo termo $b^2$. O sinal negativo da resposta local é esperado porque um $\beta$ positivo eleva a energia de spin acima e reduz a de spin abaixo.

## 4. O que muda em um estado magnético

Em geral a resposta inclui blocos mistos,

$$
\begin{pmatrix}\delta N\\ \delta M\end{pmatrix}=
\mathcal R\begin{pmatrix}\delta\alpha\\ \delta\beta\end{pmatrix},\qquad
\mathcal R=\begin{pmatrix}\chi&B\\ C&\Gamma\end{pmatrix}.
$$

A extensão mede o canal magnético com $\delta\alpha=0$, permitindo relaxação de carga. Quando as inversas existem, o bloco magnético de $\mathcal R^{-1}$ é $(\Gamma-C\chi^{-1}B)^{-1}$. Ele coincide com $\Gamma^{-1}$ quando os canais desacoplam, por exemplo em uma referência simétrica sob troca dos spins. Em ímãs, especificar o protocolo é essencial. Para obter a curvatura a carga local fixa seria necessário calcular também os blocos mistos, para ambas as respostas. Não se deve identificar automaticamente o resultado com `J0`, com um parâmetro de Liechtenstein ou com a diferença entre U e um $U_\mathrm{eff}$ de outra parametrização.

## 5. Implementação e controle numérico

A opção `hund_j=.true.` em `&INPUTHP` seleciona o canal de spin em uma execução própria. O arquivo `prefix.Hund_J.dat` contém as estimativas de condicionamento e o valor local por sítio. Com `iverbosity=2` também são gravadas as matrizes `gamma0` e `gamma`. Os intermediários ficam em `outdir/HP_J/`. Os nomes internos `chi0` e `chi` representam essas respostas magnéticas durante a execução de J.

| Arquivos em `HP/src` | Modificação |
|---|---|
| `hpcom.f90`, `hp_readin.f90`, `hp_bcast_input.f90` | Estado, leitura, verificações, diretório e transmissão MPI |
| `hp_dvpsi_pert.f90` | Troca de sinal do vetor externo para `isk(ikk)==2` antes de gravar o buffer |
| `hp_solve_linear_system.f90` | Interrompe J se a solução independente não convergir |
| `hp_dnsq.f90`, `hp_calc_chi.f90` | Projeção magnética na convergência e nas duas respostas finais |
| `hp_postproc.f90` | Reconstrução nativa, inversão LAPACK e saída separada |

O cálculo usa `DGETRF`, `DGECON` e `DGETRI`. Falhas de fatoração, respostas não finitas ou `rcond < 1e-12` interrompem o cálculo. Essa proteção numérica não garante precisão física. Respostas pequenas podem amplificar o erro mesmo com bom condicionamento relativo. Não se aplica o fundo de neutralidade de carga ao canal magnético. Não se usa pseudoinversa silenciosa.

Persistem as restrições do HP 7.5, incluindo um canal Hubbard por espécie, projetores `atomic` ou `ortho-atomic`, ausência de `Hubbard_J0` inicial diferente de zero e incompatibilidade com o modo otimizado `K_POINTS gamma`. Para J, use `nspin=2` sem SOC ou não colinearidade. A opção `determine_num_pert_only` deve ser usada no modo de carga. A rotina não foi validada para metais, PAW, USPP, antiferromagnetos ou execução fracionada. Em casos magnéticos, verifique as equivalências de sítios e a estabilidade da ordem de spin.

## 6. Validação e limites

Compilação serial em Linux x86-64 com GFortran 14.2, BLAS, LAPACK e FFTW3. Neste ambiente foram usados pacotes locais, opções `-O0 -fallow-argument-mismatch`, definição `__FFTW3` e fontes de devxlib e MBD nos commits registrados pelo QE. A obtenção automática desses submódulos foi substituída localmente por arquivos dos mesmos commits. Os ajustes locais de compilação ficam fora dos fontes distribuídos.

O teste em Fortran `tests/check_si.f90` verifica o caso com um único ponto q. A tabela inclui também verificações realizadas separadamente durante o desenvolvimento. O Si diamante usa uma malha k de 2×2×2, corte de 20 Ry, projetores Si-3p ortogonalizados e semente de 0,000001 eV. São parâmetros de teste. Os testes de regressão usaram o executável original como referência.

| Verificação | Resultado observado |
|---|---|
| U e U+V originais | Arquivos de parâmetros, incluindo `HUBBARD.dat` no caso U+V, idênticos byte a byte |
| J após SCF com U+V | Arquivo de J produzido |
| J com q de 1×1×1 | 0,404225 eV em ambos os sítios |
| J com q de 2×2×2 | 0,468700 eV em ambos os sítios |
| Resposta independente | Coincidência dos canais de carga e spin no Si simétrico |
| Inversão em Γ | Conferida também pela expressão analítica de uma matriz 2×2 |
| Entradas inválidas | Rejeição de `nspin=1` e `background='neutral'` no modo J |

O teste `fd.in` distingue os dois Si por rótulo, usa o mesmo pseudopotencial e aplica `Hubbard_beta(1)` somente no primeiro. Duas execuções do `pw.x` com $h=0,01$ eV estimam $[M^I(+h)-M^I(-h)]/(2h)$. A perturbação é periódica na célula primitiva e portanto compara a primeira coluna blindada em $\mathbf q=0$.

| Sítio | Diferenças finitas (1/eV) | DFPT (1/eV) |
|---|---:|---:|
| 1 | −0,613500 | −0,613681 |
| 2 | +0,538500 | +0,538203 |

A tolerância absoluta desse teste é 0,003 por eV, considerando também a precisão impressa pelo PW. A comparação verifica a resposta blindada. A resposta independente foi verificada por simetria e J por consistência algébrica. Falta uma referência independente de J em um material magnético.

**Antes de publicar resultados**, convirja cortes, malhas k e q, limiares SCF e DFPT, número de bandas quando aplicável, smearing e subespaços. Repita a verificação com vários campos pequenos e controle o erro de arredondamento. A variação de aproximadamente 0,0645 eV entre as duas malhas demonstra que o exemplo não estabelece um valor convergido para o Si.

## 7. Referências

- Cococcioni e de Gironcoli, [resposta linear para U](https://doi.org/10.1103/PhysRevB.71.035105).
- Campo e Cococcioni, [DFT+U+V](https://doi.org/10.1088/0953-8984/22/5/055602).
- Timrov, Marzari e Cococcioni, [Hubbard por DFPT](https://doi.org/10.1103/PhysRevB.98.085127) e [programa HP](https://doi.org/10.1016/j.cpc.2022.108455).
- Linscott et al., [resposta resolvida por spin e definições de U e J](https://doi.org/10.1103/PhysRevB.98.235157).
- [Tutorial de resposta linear U e J do ABINIT](https://docs.abinit.org/tutorial/lruj/) para comparação de convenções.
- [Fontes do QE 7.5](https://github.com/QEF/q-e/tree/qe-7.5) e [documentação de entrada do HP](https://www.quantum-espresso.org/Doc/INPUT_HP.html).
