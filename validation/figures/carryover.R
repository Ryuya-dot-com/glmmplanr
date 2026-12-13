# Three views of the original 15-case screen. Independent checks are tabulated separately.
library(ggplot2)
font <- Sys.getenv("PILOT_FONT","Hiragino Sans")
a <- read.csv("validation/carryover_screen.csv")
stopifnot(identical(a$id, rep(1:15, each=3)), all(a$n == 2048L),
          all(a$valid_null == a$n), all(a$valid_planned == a$n))
a$analysis <- factor(a$model, c("omit","one_way","two_way"),
  c("履歴の調整なし","検索練習 → 再学習を調整","両方向を別々に調整"))
a$x <- factor(a$people, c(36,48,64), c("36人 × 32語","48人 × 24語","64人 × 18語"))
a$y <- 5L - (a$id-1L) %/% 3L
labels <- c("10%を無作為に未提示","中間休憩で消失","再学習 → 検索練習","検索練習 → 再学習","持ち越しなし")
ink <- "#18384A"
fills <- setNames(viridisLite::viridis(3,end=.66),c("fail","hold","pass"))
render_metric <- function(key,title,limit,rule) {
  lo <- a[[paste0(key,"_lo")]]
  hi <- a[[paste0(key,"_hi")]]
  ok <- if (key == "fpr") hi <= limit else lo >= limit
  bad <- if (key == "fpr") lo > limit else hi < limit
  a$state <- ifelse(ok,"pass",ifelse(bad,"fail","hold"))
  a$text <- ifelse(ok,"#123B3A",ifelse(bad,"#440154","#3B4382"))
  a$value <- sprintf("%s %.1f%%",ifelse(ok,"○",ifelse(bad,"×","△")),a[[key]]*100)
  a$interval <- sprintf("%.2f–%.2f",100*lo,100*hi)
  p <- ggplot(a,aes(x,y)) +
    geom_tile(aes(fill=state),width=.965,height=.936,alpha=.17) +
    geom_text(aes(y=y+.135,label=value,colour=text),family=font,fontface="bold",size=4.05) +
    geom_text(aes(y=y-.19,label=interval,colour=text),family=font,size=3.13) +
    scale_colour_identity() +
    scale_fill_manual(values=fills,guide="none") +
    scale_y_continuous(breaks=1:5,labels=labels,expand=expansion(add=.03)) +
    scale_x_discrete(position="top",expand=expansion(add=.50)) +
    facet_grid(cols=vars(analysis)) +
    labs(title=title,subtitle=paste0(rule,"　　　○ 達成　 △ 保留　 × 未達"),
      caption=paste0("探索時の推定値と点ごとの95% Wilson区間（%）。各シナリオで帰無・対立を各2,048回実施。判定には丸める前の区間端を使用。\n",
        "下の2行は「検索練習 → 再学習」の影響を仮定。1,152試行を予定し、未提示の条件では平均約1,037試行を実施。")) +
    theme_minimal(base_family=font,base_size=12) +
    theme(text=element_text(colour=ink),panel.grid=element_blank(),axis.title=element_blank(),
      strip.placement="outside",strip.background=element_rect(fill=ink,colour=NA),
      strip.text=element_text(colour="white",face="bold",size=11,margin=margin(9,3,9,3)),
      axis.text.x=element_text(size=9.2,colour=ink,margin=margin(6,0,5,0)),
      axis.text.y=element_text(size=10.8,colour=ink,margin=margin(r=10)),
      panel.spacing=grid::unit(12,"pt"),plot.title.position="plot",plot.caption.position="plot",
      plot.title=element_text(size=18,face="bold",margin=margin(b=6)),
      plot.subtitle=element_text(size=11,margin=margin(b=15)),
      plot.caption=element_text(hjust=0,size=10,lineheight=1.4,colour="#405D6A",margin=margin(t=12)),
      plot.margin=margin(17,19,16,19))
  ggsave(paste0("validation/figures/carryover_",key,".png"),p,
         width=12.5,height=6.25,device=ragg::agg_png,dpi=155,bg="white")
}
render_metric("fpr","偽陽性率　直接効果がゼロのときに差を検出する割合",.075,
              "名目水準は両側5%。この例では区間上限が7.5%以下なら達成")
render_metric("power","検出力　想定した直接効果があるときに差を検出する割合",.80,
              "この例では区間下限が80%以上なら達成。偽陽性率と被覆率も確認する")
render_metric("coverage","被覆率　95%区間が想定した直接効果を含む割合",.925,
              "この例では区間下限が92.5%以上なら達成")
