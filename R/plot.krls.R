plot.krls <-
function(x,
         which=c(1:2),
         main="distributions of pointwise marginal effects",
         setx="mean",
         ask = prod(par("mfcol")) < nplots,
         nvalues = 50,
         probs = c(.25,.75),
         ...)
      {
            
        if (!inherits(x, "krls")) {
          stop("x is not of class 'krls'")
        }
     
        d <- ncol(x$X)
        n <- nrow(x$X)
        if(length(probs)!=2){
          stop("length(probs) must be 2")
        }
        
        # columns declared in cat_columns: shown by level, and held at
        # their most frequent level when other predictors vary
        is_cat <- seq_len(d) %in% x$prep$cat_idx

       # check setx
        if(is.numeric(setx)){
          if(length(setx)!=d){
           stop("length(setx) must be equal to number of predictors") 
          }
          if(any(is_cat) && !all(vapply(seq_len(d),function(j) is.numeric(.raw_col(x$X,j)),logical(1)))){
           stop("setx must be one of mean or median when X has non-numeric predictors")
          }
          setx <- as.list(setx)
         } else {
           if(length(setx)!=1){stop("setx must be one of mean or median")}
           if(sum(setx %in% c("mean","median"))<1){stop("setx must be one of mean or median")}
           setfun <- if(setx=="mean") mean else stats::median
           setx <- lapply(seq_len(d),function(j){
             col <- .raw_col(x$X,j)
             if(is_cat[j]){
               col[match(names(which.max(table(as.character(col)))),as.character(col))]
             } else setfun(col)
           })
          }
        
nplots <- 0
if(1 %in% which){ nplots <- nplots + 1}
if(2 %in% which){ nplots <- nplots + d}        
   
    if (ask) {
        oask <- devAskNewPage(TRUE)
        on.exit(devAskNewPage(oask))
    }
 
        if(is.null(colnames(x$X))){
          colnames(x$X) <- paste("x",1:d,sep="") 
          } 
        
        # derivatives
        if(is.null(x$derivatives)){
          cat("recompute krls x with krls(...,derivative = TRUE) to plot marginal effects\n")
         } else {
          # with cat_columns there is one derivative per dummy, already named
          if(!any(is_cat)) colnames(x$derivatives) <- colnames(x$X)
         
          if(1 %in% which){ # histograms of partial derivatives
          form <-  as.formula(paste("~",paste(vapply(colnames(x$derivatives),function(v) deparse(as.name(v),backtick=TRUE),""),collapse="+"),sep=""))
          
          #require(lattice)
          requireNamespace("lattice", quietly = TRUE)
          
          print(lattice::histogram(form,
                    data=data.frame(x$derivatives,check.names=FALSE),
                    breaks=NULL,
                    main=main
                    ,...)
                )
          #if(length(which)!=1){readline("Press any key for next plot")}
          }
         }
          
          if(2 %in% which){  # conditional expectation plots
              for(i in 1:d){
                col <- .raw_col(x$X,i)
                
                if(is_cat[i]){ # E[Y|X] at each observed level
                  lev <- x$prep$cat_levels[[match(i,x$prep$cat_idx)]]
                  lev <- lev[lev %in% as.character(col)]
                  Xi  <- col[match(lev,as.character(col))]
                } else if(length(unique(col))==2){ # E[Y|X] for binary Xs
                  Xi <- c(min(col),max(col))
                } else {
                # E[Y|X] plots for cont Xs
                  q  <- quantile(col,probs=probs)
                  Xi <- seq(q[[1]],q[[2]],length.out=nvalues)
                }
                # a data frame can hold factor and numeric columns together
                Newdata      <- lapply(setx,rep,times=length(Xi))
                Newdata[[i]] <- Xi
                names(Newdata) <- colnames(x$X)
                Newdata <- data.frame(Newdata,check.names=FALSE,stringsAsFactors=FALSE)
                if(!any(is_cat)) Newdata <- as.matrix(Newdata)
                at <- if(is_cat[i]) seq_along(Xi) else Xi
                pout      <- predict(x,newdata=Newdata,se=TRUE)
                Ylo <- pout$fit-1.96*pout$se
                Yhi <- pout$fit+1.96*pout$se
                plot(y=pout$fit,x=at,
                     xaxt=if(is_cat[i]) "n" else "s",
                     xlab=colnames(x$X)[i],
                     ylab=c("E[Y|X]"),
                     ylim=c(min(Ylo) -.25*sqrt(var(pout$fit)),
                            max(Yhi))+.25*sqrt(var(pout$fit)),pch=19
                     )
                if(is_cat[i]) axis(1,at=at,labels=lev)
                arrows(x0=at,y0=Ylo,y1=Yhi,length = 0)
                
              }
          }  
          
}





