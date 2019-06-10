`r table_nums('tab 1')`
```{r table 1}
library(magick)
library(magrittr)
kable(censored_results,"latex", booktabs = T) %>%  save_kable("tables/test.png")
```
```{r censored results, include=FALSE}
censored_results <- data.frame(Treatment = c('SaV', 'NoV GI', 'NoV GII'),
                               Total = c( 86.91, 71.72, 74.06 ),
                               `Production area` = c (79.79,  59.59, 58.08 ),
                               `End Product`  = c(93.04, 82.17,87.82)
)
```
