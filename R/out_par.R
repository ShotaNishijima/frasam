
#' SAMのFixed effect parametersの表を出力する
#'
#' @export
#'
out_par = function(res,filename=NULL) {
  # phi1 = as.numeric(res$rep$value[names(res$rep$value)=="phi1"])
  param_table = data.frame("FE"=names(res$rep$par.fixed),"MLE" = res$rep$par.fixed,"SE"=sqrt(diag(res$rep$cov.fixed))) %>%
    mutate("Gradient" = res$rep$gradient.fixed) %>%
    mutate("Unlinked value" =
             dplyr::case_when(str_detect(FE,"logit") ~ 1/(1+exp(-MLE)),
                             str_detect(FE,"phi") ~ tanh(MLE/2),
                             TRUE ~ exp(MLE)))

  if(is.null(filename)) filename <- "FE_parameter_table"
  write.csv(param_table,file=paste0(filename,".csv"),row.names = FALSE)

  return(param_table)
}
