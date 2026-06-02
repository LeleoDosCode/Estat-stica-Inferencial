# Calculadora de Testes de Hipóteses

Uma calculadora interativa para realizar testes de hipóteses estatísticas (Z e T) com visualização de resultados e passo a passo.

## Estrutura do Projeto

```
calculadora_hipoteses.html   # Página principal
css/
  └── styles.css             # Todos os estilos CSS
js/
  └── script.js              # Lógica JavaScript da aplicação
```

## Tecnologias Utilizadas

- HTML5
- CSS3 (com variáveis CSS e animações)
- JavaScript Vanilla
- Fonte: Nunito e Ubuntu Mono (via Google Fonts)

## Funcionalidades

- Teste Z para média (σ conhecido ou n ≥ 30)
- Teste T para média (σ desconhecido e n < 30)
- Teste Z para proporção
- Suporte a testes unicaudais e bicaudais
- Cálculo automático de estatística de teste, p-valor e veredicto
- Visualização da distribuição com região de rejeição destacada
- Explicação passo a passo do cálculo
- Design responsivo com efeito de vidro (glassmorphism)

## Como Usar

1. Abra o arquivo `calculadora_hipoteses.html` em qualquer navegador moderno
2. Defina a hipótese nula (H₀)
3. Selecione o tipo de teste (Z-média, T-média ou Z-proporção)
4. Insira os dados amostrais
5. Defina o nível de significância (α)
6. Clique em "✦ Executar Teste" para ver os resultados
7. Use "▶ Ver resolução passo a passo" para ver os detalhes do cálculo
8. Clique em "Limpar" para reiniciar

## Desenvolvimento

Este projeto foi arquitetado seguindo boas práticas de separação de preocupações:
- HTML: estrutura e conteúdo
- CSS: apresentação e estilo
- JavaScript: comportamento e lógica

Para modificar o estilo, edite o arquivo em `css/styles.css`.
Para modificar a funcionalidade, edite o arquivo em `js/script.js`.

## Licença

Projeto educacional criado para a disciplina de Estatística Inferencial na Fatec.