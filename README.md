<div align="center">

# Onde cortar?

### Teoria de decisão, identificabilidade e estimação do limiar de classificação em escalas de autorrelato de ansiedade

**Mateus Gomes de Araujo** · Dezembro de 2026

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24845633.svg)](https://doi.org/10.5281/zenodo.24845633)
[![Paper](https://img.shields.io/badge/paper-PDF-b31b1b.svg)](paper/paper.pdf)
[![Compilar paper](https://github.com/Mathweuzz/paper-limiar-ansiedade/actions/workflows/latex.yml/badge.svg)](https://github.com/Mathweuzz/paper-limiar-ansiedade/actions/workflows/latex.yml)
[![Testar scripts](https://github.com/Mathweuzz/paper-limiar-ansiedade/actions/workflows/python.yml/badge.svg)](https://github.com/Mathweuzz/paper-limiar-ansiedade/actions/workflows/python.yml)
[![Texto: CC BY 4.0](https://img.shields.io/badge/texto-CC%20BY%204.0-lightgrey.svg)](LICENSE-CC-BY-4.0)
[![Código: MIT](https://img.shields.io/badge/código-MIT-blue.svg)](LICENSE)
[![Python 3.12+](https://img.shields.io/badge/python-3.12%2B-3776ab.svg)](requirements.txt)

[**Ler o paper (PDF)**](paper/paper.pdf) · [**Zenodo**](https://doi.org/10.5281/zenodo.24845633) · [**Como citar**](#como-citar)

</div>

---

## Resumo

Pede-se a *N* pessoas que indiquem, numa escala inteira de 0 a *x*, o quanto se consideram ansiosas. **A partir de qual valor uma pessoa deve ser classificada como ansiosa?**

O trabalho mostra que a resposta depende de três ingredientes que precisam ser declarados: **(i)** um critério externo do que significa *ser* ansioso, **(ii)** a prevalência da condição e **(iii)** a razão entre os custos de falsos negativos e falsos positivos. O problema é formalizado como uma decisão bayesiana sobre uma classe latente; os resultados teóricos são acompanhados de um estudo de Monte Carlo (48 cenários × 500 réplicas) e de um exemplo ilustrativo.

## Principais resultados

| | Resultado | Em uma frase |
|---|---|---|
| **Teorema 2** | Otimalidade das regras de limiar | Sob razão de verossimilhança monótona, a regra ótima é sempre um limiar, com posição explícita em função da prevalência e dos custos. |
| **Corolário 3** | O que o índice de Youden supõe | Maximizar Youden equivale a supor *C*<sub>FN</sub>/*C*<sub>FP</sub> = (1 − π)/π; com π = 0,20, um falso negativo vale quatro falsos positivos. |
| **Teorema 5** | Não identificação sem critério externo | As respostas a um único item são compatíveis com **qualquer** limiar: todo "corte sem padrão-ouro" vem de hipóteses, e não dos dados. |
| **Teorema 7** | Cotas de amostra finita | Com subamostra de validação, a probabilidade de errar o corte e o *regret* decaem exponencialmente no número de casos (DKW com a constante de Massart). |

<p align="center">
  <img src="docs/fig4_simulacao.png" width="85%" alt="Regret médio por tamanho amostral para os sete procedimentos">
</p>
<p align="center"><sub><b>Simulação.</b> Só os métodos com critério externo (Youden com padrão-ouro completo ou com validação de 20%) convergem para o corte ótimo à medida que <i>N</i> cresce; modelos de mistura mal especificados e regras distribucionais não.</sub></p>

<table>
<tr>
<td width="50%"><img src="docs/fig1_mistura.png" alt="Misturas ajustadas no exemplo"></td>
<td width="50%"><img src="docs/fig3_bayes.png" alt="Corte de Bayes em função da prevalência"></td>
</tr>
<tr>
<td><sub><b>Exemplo.</b> Duas misturas ajustadas aos mesmos dados levam a cortes diferentes (4 e 2); o corte verdadeiro é 4.</sub></td>
<td><sub><b>Decisão.</b> O corte ótimo desce quando a prevalência ou o custo do falso negativo aumentam.</sub></td>
</tr>
</table>

## Estrutura do repositório

```
.
├── paper/
│   ├── paper.tex          # fonte LaTeX
│   ├── paper.pdf          # artigo compilado
│   └── fig/               # figuras vetoriais (PDF)
├── src/
│   ├── simulacao.py       # modelos geradores, estimadores e estudo de Monte Carlo
│   ├── exemplo.py         # exemplo ilustrativo (N = 800) e Figuras 1 a 3
│   └── figuras_simulacao.py  # Figura 4 e Tabela 1
├── results/               # resultados brutos (JSON) e tabela gerada
├── docs/                  # imagens de pré-visualização deste README
├── Makefile
├── requirements.txt
├── CITATION.cff
├── LICENSE                # MIT (código)
└── LICENSE-CC-BY-4.0      # CC BY 4.0 (texto e figuras)
```

## Reprodução

Requisitos: Python 3.12+ e uma distribuição TeX com `pdflatex` e suporte a português (`babel` com `brazilian`).

```bash
git clone https://github.com/Mathweuzz/paper-limiar-ansiedade.git
cd paper-limiar-ansiedade
pip install -r requirements.txt

make figuras     # Figura 4 e Tabela 1 a partir dos resultados salvos (segundos)
make exemplo     # exemplo ilustrativo e Figuras 1 a 3 (alguns minutos)
make simulacao   # Monte Carlo completo, R = 500 (horas; use R=50 para um teste rápido)
make paper       # compila paper/paper.pdf
```

Todas as sementes aleatórias estão fixadas nos scripts. **Nenhum dado real de pessoas foi utilizado: todos os dados são simulados.**

## Como citar

```bibtex
@misc{araujo2026ondecortar,
  author    = {Araujo, Mateus Gomes de},
  title     = {Onde cortar? Teoria de decisão, identificabilidade e estimação do
               limiar de classificação em escalas de autorrelato de ansiedade},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.24845633},
  url       = {https://doi.org/10.5281/zenodo.24845633},
  note      = {Preprint}
}
```

> Araujo, M. G. de (2026). *Onde cortar? Teoria de decisão, identificabilidade e estimação do limiar de classificação em escalas de autorrelato de ansiedade* [Preprint]. Zenodo. https://doi.org/10.5281/zenodo.24845633

## Licença

- **Texto, figuras e PDF:** [Creative Commons Atribuição 4.0 Internacional](LICENSE-CC-BY-4.0)
- **Código:** [MIT](LICENSE)

## Uso de inteligência artificial

A redação, as demonstrações e o código foram produzidos com o auxílio de um assistente de IA (Claude, da Anthropic). O autor revisou o conteúdo e assume integral responsabilidade por ele.
