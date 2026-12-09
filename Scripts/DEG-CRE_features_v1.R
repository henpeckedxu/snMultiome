##plot features of CREs linked to DEnpgs.##
df_gene_peak_link <- readRDS('./processed_data/CRE_analysis/df_gene_peak_link_v2.rds')
df_plot <- df_gene_peak_link[,c('peak', 'zscore','cre_distance', 'pvalue')] %>% distinct(peak,.keep_all = TRUE)
df_plot$relative_pos <- ifelse(df_plot$cre_distance<0, 'up', 'down')
df_plot$reg_effect <- ifelse(df_plot$zscore<0, 'neg', 'pos')
df_plot_temp <- as.data.frame.matrix(table(df_plot$relative_pos, df_plot$reg_effect))
df_plot_temp$total <- rowSums(df_plot_temp)
df_plot_temp <- df_plot_temp[c('up', 'down'), c('total', 'pos', 'neg')]
df_plot_new <- data.frame(
  category = rep(c('cat1','cat2','cat3'), each=2),
  group = rep(c('g1','g2'), times=3),
  value = unlist(df_plot_temp)
)

##correlation between distance to TSS and zscore for each CRE
df_plot_temp <- df_plot[abs(df_plot$cre_distance)>1000&(df_plot$zscore>0),]
cor.test(abs(df_plot_temp$cre_distance), abs(df_plot_temp$zscore))
ggplot(df_plot_temp, aes(x = abs(cre_distance), y = abs(zscore))) + 
  geom_point()

##no. of CREs with positive or negative correlation 
ggplot(df_plot_new, aes(x=group,y=value, fill = category)) +
  geom_bar(
    stat = "identity",
    position = position_dodge(width = 0.7), # Adjust width for overlap amount (0.7 means 30% overlap with default bar width 0.9)
    width = 0.9 # Adjust bar width
  ) +
  scale_fill_manual(values=c("#fe218b", "#fed700", "#21b0fe"))+
  scale_x_discrete(labels = c('',''))+
  scale_y_continuous(limits=c(0, 100))+
  theme(axis.text.y = element_text(size=40), axis.text.x = element_text(size=40), axis.title.y = element_blank(),axis.title.x = element_blank(), 
        legend.position = "none")

##Distance to TSS for Upstream and Downstream CREs
df_plot_new <- df_plot
df_plot_new$relative_pos <- factor(df_plot_new$relative_pos, levels = c("up", "down"))
ggplot(df_plot_new, aes(x = relative_pos, y = abs(cre_distance)/1000, fill=relative_pos)) +
  geom_violin()+
  scale_fill_manual(values=c("#6a7d97", "#8bbc83"))+
  geom_jitter(width = 0.2)+
  geom_boxplot(width = 0.1, fill = "white")+
  scale_x_discrete(labels = c('', ''))+
  theme(axis.text.y = element_text(size=30), axis.text.x = element_text(size=30), axis.title.y = element_blank(),axis.title.x = element_blank(), 
        legend.position = "none")

##Distance to TSS for CREs with positive or negative correlation 
df_plot_new$reg_effect <- factor(df_plot_new$reg_effect, levels = c("pos", "neg"))
ggplot(df_plot_new, aes(x = reg_effect, y = abs(cre_distance)/1000, fill=reg_effect)) +
  geom_violin()+
  scale_fill_manual(values=c("#fed700", "#21b0fe"))+
  geom_jitter(width = 0.2)+
  geom_boxplot(width = 0.1, fill = "white")+
  scale_x_discrete(labels = c('', ''))+
  theme(axis.text.y = element_text(size=30), axis.text.x = element_text(size=30), axis.title.y = element_blank(),axis.title.x = element_blank(), 
        legend.position = "none")
