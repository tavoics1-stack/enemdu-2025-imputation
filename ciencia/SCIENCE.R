# Núcleo científico derivado de P1-R8 Native A03, utilizado para la simulación principal.
ck <- function(ok, message) { if (!isTRUE(ok)) stop(message, call. = FALSE); invisible(TRUE) }

hobj <- function(x) digest::digest(x, algo = "sha256", serializeVersion = 3)

hfile <- function(path) digest::digest(file = path, algo = "sha256")

candidate_config <- function() list(contract_version = "CANDIDATO_v0.2", schema_version = "CANDIDATO_TEST_1",
  contract_hash = "8b7e6247cff69418db99e9575c0954a6cac1c7bd466a69cfe7c8fb93c48e44f6",
  freeze_version = 2L, n = 5000L, R = 267L, m = 50L, maxit = 20L,
  ntree = 300L, maxiter = 10L, backend = "ranger", num.threads = 1L, parallelize = "no",
  OR = c(woman = 1.50, age = .80, rural = 1.35, le20 = 1.50, ge40 = .85),
  root_interval = c(-30,30), root_tol = 1e-12, residual_tol = 1e-10,
  critical = 3.0195259685586815, rng = c("L'Ecuyer-CMRG","Inversion","Rejection"))

check_config <- function(config) ck(identical(config, candidate_config()), "CONFIG_FROZEN_MISMATCH")

conditions <- function() data.frame(condition_id = c(paste0("MCAR",c(10,20,30)),paste0("MAR",c(10,20,30)),paste0("MNAR",c(10,20,30))),
  mechanism = rep(c("MCAR","MAR","MNAR"),each=3), target = rep(c(.1,.2,.3),3))

hours_levels <- function() c("\u226420","21-39","\u226540")

p1_names <- function() c("horas_cat","sexo","p03","nnivins","p46","grupo1","rama1","area","log_fexp")

predictor_semantics <- function(requested,effective) {
  canonical<-matrix(0,9,9,dimnames=list(p1_names(),p1_names()));canonical[1,-1]<-1
  valid<-function(x) is.matrix(x) && is.numeric(x) && !anyNA(x) &&
    identical(dim(x),dim(canonical)) && identical(dimnames(x),dimnames(canonical)) &&
    identical(as.double(x),as.double(canonical))
  checks<-c(requested_P1=valid(requested),effective_P1=valid(effective),
    dimensions=identical(dim(requested),dim(effective)),dimnames=identical(dimnames(requested),dimnames(effective)),
    NA_positions=identical(is.na(requested),is.na(effective)),
    exact_values=identical(as.double(requested),as.double(effective)),
    zero_structure=identical(requested==0,effective==0))
  list(PREDICTOR_STRUCTURE_CHANGED=!all(checks),
    PREDICTOR_REPRESENTATION_CHANGED=!identical(typeof(requested),typeof(effective)),
    requested_type=typeof(requested),effective_type=typeof(effective),checks=checks,
    normalization="as.double exacta de matrices numericas 0/1; sin tolerancia")
}

state_valid <- function(s) {
  if(!is.integer(s) || length(s)!=7L || anyNA(s) || s[1]!=10407L) return(FALSE)
  # Las dos componentes MRG32k3a deben estar en sus modulos y no ser cero.
  u<-ifelse(s[-1]<0,as.double(s[-1])+2^32,as.double(s[-1]))
  if(any(u[1:3]>=4294967087) || any(u[4:6]>=4294944443) ||
     all(u[1:3]==0) || all(u[4:6]==0)) return(FALSE)
  next_state<-tryCatch(parallel::nextRNGStream(s),error=function(e)NULL)
  is.integer(next_state) && length(next_state)==7L && !anyNA(next_state) && next_state[1]==10407L
}

with_state <- function(s, operation) {
  ck(state_valid(s), "INVALID_FULL_RNG_STATE")
  old_kind <- RNGkind(); exists_seed <- exists(".Random.seed",.GlobalEnv,inherits=FALSE)
  if (exists_seed) old <- get(".Random.seed",.GlobalEnv)
  on.exit({ do.call(RNGkind,as.list(old_kind)); if(exists_seed) assign(".Random.seed",old,.GlobalEnv)
    else if(exists(".Random.seed",.GlobalEnv,inherits=FALSE)) rm(".Random.seed",envir=.GlobalEnv) },add=TRUE)
  do.call(RNGkind,as.list(candidate_config()$rng)); assign(".Random.seed",s,.GlobalEnv)
  warnings <- character(); err <- NULL
  value <- tryCatch(withCallingHandlers(operation(), warning=function(w) {
    warnings <<- c(warnings,conditionMessage(w)) # No se silencian warnings.
  }), error=function(e) {err <<- conditionMessage(e); NULL})
  list(value=value, start=s, end=get(".Random.seed",.GlobalEnv), warnings=warnings, error=err)
}

validate_schema <- function(d, masked=FALSE) {
  ck(is.data.frame(d) && all(p1_names() %in% names(d)),"P1_COLUMNS")
  ck(is.ordered(d$horas_cat) && identical(enc2utf8(levels(d$horas_cat)),hours_levels()),"TARGET_UNICODE_ORDER")
  ck(all(vapply(d[c("sexo","nnivins","p46","grupo1","rama1","area")],is.factor,logical(1))),"FACTOR_CLASSES")
  ck(identical(levels(d$sexo),c("Hombre","Mujer")) && identical(levels(d$area),c("1","2")),"DOMAIN_LEVELS")
  ck(is.numeric(d$p03) && is.numeric(d$log_fexp) && all(is.finite(d$p03)) && all(is.finite(d$log_fexp)),"NUMERIC_P1")
  ck(!anyNA(d[setdiff(p1_names(),"horas_cat")]) && (masked || !anyNA(d$horas_cat)),"P1_MISSING")
  if("fexp" %in% names(d)) ck(is.numeric(d$fexp) && all(is.finite(d$fexp)) && all(d$fexp>0) &&
    identical(as.numeric(d$log_fexp),as.numeric(log(d$fexp))),"WEIGHTS_LOG")
  invisible(TRUE)
}

estimands <- function(y,sex,w) {
  ck(length(y)==length(w) && length(sex)==length(w) && length(w)>0L && !anyNA(y) &&
    !anyNA(sex) && all(as.character(y) %in% hours_levels()) && all(as.character(sex) %in% c("Hombre","Mujer")) &&
    all(is.finite(w)) && all(w>0),"ESTIMAND_INPUT")
  th<-vapply(c("Hombre","Mujer"),function(s) {
    sel<-sex==s; ck(any(sel),"SEX_DENOMINATOR_ZERO")
    vapply(hours_levels(),function(k) sum(w[sel]*(y[sel]==k))/sum(w[sel]),numeric(1))
  },numeric(3))
  ans<-c(th[,1],th[,2],th[,1]-th[,2]); names(ans)<-c(paste0("theta_H_",c("le20","21_39","ge40")),
    paste0("theta_M_",c("le20","21_39","ge40")),paste0("Delta_",c("le20","21_39","ge40")))
  ck(all(is.finite(ans)) && max(abs(colSums(th)-1))<1e-12 && abs(sum(ans[7:9]))<1e-12,"ESTIMAND_INVARIANTS"); ans
}

missingness <- function(d, condition, config, OR) {
  check_config(config); ck(identical(OR,config$OR),"FROZEN_OR_REQUIRED")
  validate_schema(d); spec<-conditions(); i<-match(condition,spec$condition_id); ck(!is.na(i),"UNKNOWN_CONDITION")
  n<-nrow(d); target<-spec$target[i]; kind<-spec$mechanism[i]
  if(kind=="MCAR") {A<-rep(FALSE,n); A[sample.int(n,round(n*target),replace=FALSE)]<-TRUE
    return(list(A=A,prob=rep(target,n),alpha=NA_real_,residual=0,mechanism=kind,target=target,OR=OR))}
  age_sd<-sd(d$p03); ck(is.finite(age_sd) && age_sd>0,"AGE_SD_REVIEW_REQUIRED")
  eta<-log(OR['woman'])*(d$sexo=="Mujer")+log(OR['age'])*(d$p03-mean(d$p03))/age_sd+log(OR['rural'])*(d$area=="2")
  if(kind=="MNAR") eta<-eta+log(OR['le20'])*(d$horas_cat==hours_levels()[1])+log(OR['ge40'])*(d$horas_cat==hours_levels()[3])
  root<-uniroot(function(a) mean(plogis(a+eta))-target,interval=config$root_interval,tol=config$root_tol)
  prob<-plogis(root$root+eta); residual<-mean(prob)-target
  ck(abs(residual)<=config$residual_tol,"ALPHA_RESIDUAL")
  list(A=as.logical(rbinom(n,1,prob)),prob=prob,alpha=root$root,residual=residual,eta=eta,
    age_mean=mean(d$p03),age_sd=age_sd,root=root,mechanism=kind,target=target,OR=OR)
}

prepare_pair <- function(d, condition, replicate, run, plan, config=candidate_config(), test_n) {
  test_gate(plan$origin,plan$authorization); check_config(config); validate_schema(d)
  product_source_check(d,plan$authorization)
  ck(identical(plan$origin,"PRODUCTION") && is.numeric(test_n) && length(test_n)==1L &&
    is.finite(test_n) && test_n==5000L && test_n<=nrow(d) &&
    identical(plan$authorization$n,5000L),"EXACT_PRODUCTION_N5000_REQUIRED")
  sample_rng<-with_state(plan_state(plan,condition,replicate,"SAMPLE"),function() sample.int(nrow(d),test_n,replace=FALSE))
  ck(is.null(sample_rng$error),"SAMPLE_FAILED"); idx<-sample_rng$value
  sub<-droplevels(source_detached_copy(d[idx,,drop=FALSE])); validate_schema(sub)
  truth<-estimands(sub$horas_cat,sub$sexo,sub$fexp)
  mask_rng<-with_state(plan_state(plan,condition,replicate,"MISSINGNESS"),function() missingness(sub,condition,config,config$OR))
  ck(is.null(mask_rng$error),paste("MISSINGNESS_FAILED",mask_rng$error)); A<-mask_rng$value$A
  ck(any(A) && any(!A),"NO_AMPUTATED_OR_OBSERVED_REVIEW_REQUIRED")
  input<-sub[p1_names()]; input$horas_cat[A]<-NA
  unit<-paste(run,condition,sprintf("%03d",replicate),sep="__")
  list(unit_id=unit,run_id=run,condition_id=condition,replicate_id=as.integer(replicate),origin=plan$origin,
    authorization=plan$authorization,contract_version=config$contract_version,schema_version=config$schema_version,indices=idx,ids=sub$id_persona,
    true_y=sub$horas_cat,sex=sub$sexo,weights=sub$fexp,truth=truth,A=A,input=input,
    sample_rng=sample_rng,mask_rng=mask_rng,input_hash=hobj(input),source_hash=source_semantic_hash(d),source_identity=source_identity_record(d,plan$authorization),plan_hash=hobj(plan),config_hash=hobj(config))
}

score_completions <- function(completions, pair, method) {
  expected<-switch(method,MICE_POLR=50L,MISSFOREST=1L,stop("NOT_AN_IMPUTER"))
  ck(length(completions)==expected,"COMPLETION_COUNT")
  vals<-lapply(completions,function(d) {
    validate_schema(d); ck(frame_content_equal(d[setdiff(p1_names(),"horas_cat")],pair$input[setdiff(p1_names(),"horas_cat")]),"PREDICTOR_CHANGED")
    ck(identical(d$horas_cat[!pair$A],pair$true_y[!pair$A]),"OBSERVED_CHANGED")
    c(PFC=mean(d$horas_cat[pair$A]!=pair$true_y[pair$A]),estimands(d$horas_cat,pair$sex,pair$weights))
  }); per<-do.call(rbind,vals); est<-colMeans(per)[-1]; error<-est-pair$truth
  list(completion_id=seq_len(expected),per_completion=per,PFC=mean(per[,1]),estimate=est,truth=pair$truth,error=error,squared_error=error^2)
}

cca_score <- function(pair) {
  obs<-!pair$A; est<-estimands(pair$true_y[obs],pair$sex[obs],pair$weights[obs]); error<-est-pair$truth
  list(role="SECONDARY_CCA",unit_id=pair$unit_id,origin=pair$origin,estimate=est,truth=pair$truth,error=error,squared_error=error^2)
}

# Trazas observacionales: registran llamadas efectivas y warnings internos,
# incluso cuando mice los silencia dentro de MASS::polr. Se retiran al salir.

canonical_mf_completion <- function(fit) {
  ck(is.list(fit) && is.data.frame(fit$ximp) &&
    identical(names(fit$ximp),p1_names()),"FOREST_FIT_XIMP_SCHEMA")
  out<-as.data.frame(fit$ximp)
  ck(all(as.character(out$horas_cat) %in% hours_levels()),"FOREST_UNKNOWN_LABEL")
  out$horas_cat<-factor(as.character(out$horas_cat),levels=hours_levels(),ordered=TRUE)
  out
}

impute_candidate <- function(pair, method, state, config=candidate_config()) {
  test_gate(pair$origin,pair$authorization); check_config(config); ck(method %in% c("MICE_POLR","MISSFOREST"),"NOT_AN_IMPUTER")
  validate_schema(pair$input,TRUE); ck(identical(names(pair$input),p1_names()) && hobj(pair$input)==pair$input_hash,"PAIR_INPUT_CHANGED")
  ck(!exists(".candidate_trace",.GlobalEnv,inherits=FALSE),"TRACE_ALREADY_ACTIVE")
  tr<-new.env(parent=emptyenv()); tr$mice_entry<-NULL; tr$polr_states<-list(); tr$design<-list(); tr$cpp<-list(); tr$warnings<-character(); tr$mass<-0L; tr$multinom<-0L; tr$ranger<-0L
  assign(".candidate_trace",tr,.GlobalEnv); traced<-list()
  add_trace<-function(name,pkg,expr,exit_expr=NULL) {trace(name,where=asNamespace(pkg),tracer=expr,exit=exit_expr,print=FALSE); traced[[length(traced)+1L]]<<-c(name,pkg)}
  on.exit({for(z in rev(traced)) untrace(z[1],where=asNamespace(z[2])); rm(".candidate_trace",envir=.GlobalEnv)},add=TRUE)
  add_trace("signalCondition","base",quote({if(inherits(cond,"warning")) {t<-get(".candidate_trace",.GlobalEnv); t$warnings<-c(t$warnings,conditionMessage(cond))}}))
  if(method=="MICE_POLR") {
    add_trace("mice","mice",quote({t<-get(".candidate_trace",.GlobalEnv); t$mice_entry<-.Random.seed}))
    add_trace("mice.impute.polr","mice",quote({t<-get(".candidate_trace",.GlobalEnv); t$polr_states[[length(t$polr_states)+1L]]<-.Random.seed; t$design[[length(t$design)+1L]]<-colnames(x)}))
    add_trace("polr","MASS",quote({t<-get(".candidate_trace",.GlobalEnv); t$mass<-t$mass+1L}))
    add_trace("multinom","nnet",quote({t<-get(".candidate_trace",.GlobalEnv); t$multinom<-t$multinom+1L}))
  } else {
    # missForest transmite num.threads al ajuste pero no a predict.ranger.
    # Su politica soportada por entorno cubre tambien la prediccion; restaurar.
    old_threads<-Sys.getenv("R_RANGER_NUM_THREADS",unset=NA_character_)
    Sys.setenv(R_RANGER_NUM_THREADS="1")
    on.exit(if(is.na(old_threads)) Sys.unsetenv("R_RANGER_NUM_THREADS") else Sys.setenv(R_RANGER_NUM_THREADS=old_threads),add=TRUE)
    add_trace("ranger","ranger",quote({t<-get(".candidate_trace",.GlobalEnv); t$ranger<-t$ranger+1L}))
    add_trace("rangerCpp","ranger",quote({t<-get(".candidate_trace",.GlobalEnv); t$cpp[[length(t$cpp)+1L]]<-list(num_threads=num_threads,seed=seed,num_trees=num_trees,prediction=prediction_mode,state=.Random.seed)}))
  }
  input<-pair$input; requested<-NULL
  if(method=="MICE_POLR") {
    meth<-setNames(rep("",9),p1_names()); meth[1]<-"polr"
    pred<-matrix(0L,9,9,dimnames=list(p1_names(),p1_names())); pred[1,-1]<-1L
    requested<-list(method=meth,predictorMatrix=pred,m=50L,maxit=20L,seed=NA,polr.to.loggedEvents=TRUE)
    tr$native_registry<-native_diag_begin(pair,requested);tr$native_observe<-native_diag_observe
    add_trace("remove.lindep","mice",NULL,quote({t<-get(".candidate_trace",.GlobalEnv);t$native_observe(x,y,ry,returnValue(),t$native_registry)}))
    call<-function() mice::mice(input,m=50L,maxit=20L,method=meth,predictorMatrix=pred,seed=NA,
      polr.to.loggedEvents=TRUE,printFlag=FALSE)
  } else {
    input$horas_cat<-factor(as.character(input$horas_cat),levels=hours_levels(),ordered=FALSE)
    requested<-list(ntree=300L,maxiter=10L,parallelize="no",backend="ranger",num.threads=1L,R_RANGER_NUM_THREADS="1")
    call<-function() missForest::missForest(input,ntree=300L,maxiter=10L,parallelize="no",backend="ranger",num.threads=1L,verbose=FALSE)
  }
  native_started<-proc.time()
  rng<-with_state(state,function() {
    # Observar tambien salidas por error, antes de restaurar with_state.
    on.exit(signalCondition(structure(list(message="Native RNG terminal available",call=NULL,
      unit_id=pair$unit_id,method_id=method,start=state),
      class=c("candidate_rng_terminal","condition"))),add=TRUE)
    call()
  }); native_delta<-proc.time()-native_started
  performance<-list(native_elapsed=unname(native_delta["elapsed"]),
    native_cpu=unname(sum(native_delta[c("user.self","sys.self")])),
    scoring_elapsed=NA_real_,scoring_cpu=NA_real_)
  native_registry<-if(method=="MICE_POLR")tr$native_registry else NULL
  diagnostics<-as.list(tr);diagnostics$native_registry<-NULL;diagnostics$native_observe<-NULL
  fit<-rng$value; rng$value<-NULL
  if(!is.null(rng$error)) return(list(status="FAILED",rng=rng,diagnostics=diagnostics,requested=requested,performance=performance))
  events<-NULL; changed<-FALSE; comparison<-NULL
  if(method=="MICE_POLR") {
    # mild entrega cada completacion sin bind_rows ni reparacion de row.names.
    completions<-unname(lapply(mice::complete(fit,"all"),as.data.frame))
    events<-fit$loggedEvents
    comparison<-predictor_semantics(pred,fit$predictorMatrix)
    changed<-!identical(fit$method,meth) || comparison$PREDICTOR_STRUCTURE_CHANGED
    # Comprobar columnas efectivas del diseno contra su expansion solicitada.
    expected_design<-colnames(model.matrix(~.,input[-1]))[-1]
    changed<-changed || any(vapply(tr$design,function(x) !identical(x,expected_design),logical(1)))
  } else {
    completions<-list(canonical_mf_completion(fit))
  }
  metric_error<-NULL; scoring_started<-proc.time()
  scored<-tryCatch(score_completions(completions,pair,method),error=function(e){metric_error<<-conditionMessage(e);NULL})
  scoring_delta<-proc.time()-scoring_started
  performance$scoring_elapsed<-unname(scoring_delta["elapsed"])
  performance$scoring_cpu<-unname(sum(scoring_delta[c("user.self","sys.self")]))
  review<-!is.null(metric_error) || length(rng$warnings)>0L || length(tr$warnings)>0L || (!is.null(events) && nrow(events)>0L) || changed || tr$multinom>0L
  result<-list(status=if(review) "REVIEW_REQUIRED" else "VALIDATED",method_id=method,unit_id=pair$unit_id,origin=pair$origin,
    pair_hash=hobj(pair),input_hash=pair$input_hash,rng=rng,requested=requested,fit=fit,completions=completions,
    metrics=scored,metric_error=metric_error,diagnostics=diagnostics,loggedEvents=events,predictors_changed=changed,predictor_comparison=comparison,performance=performance,
    effective_method=if(method=="MICE_POLR") if(tr$multinom>0) "POLR_WITH_MULTINOM_FALLBACK" else "POLR" else "RANGER_CATEGORICAL")
  if(method=="MICE_POLR") {
    result$native_diagnostic<-native_diag_finalize(result,pair,native_registry)
    result$status<-result$native_diagnostic$diagnostic$status
  }
  result
}

# Diagnóstico de adaptaciones nativas de identificabilidad en MICE.
# Pure diagnostic contract. No imputer, RNG initialization, or data mutation.

native_diag_p1 <- function() c("horas_cat","sexo","p03","nnivins","p46","grupo1","rama1","area","log_fexp")

native_diag_hash <- function(x) digest::digest(x,algo="sha256",serializeVersion=3)

native_diag_source_hash <- function(f) {
  if(inherits(f,"functionWithTrace")) f<-attr(f,"original")
  digest::digest(paste(deparse(f,width.cutoff=500L),collapse="\n"),algo="sha256",serialize=FALSE)
}

native_diag_source_expected <- function() "0e519fda205545d18b919f26831b1203111c4ef7a5fd3db7984304c8cad8079c"

native_diag_assert <- function(ok,label) if(!isTRUE(ok)) stop(label,call.=FALSE)

native_diag_numeric_equal <- function(a,b) is.matrix(a)&&is.matrix(b)&&
  identical(dim(a),dim(b))&&identical(dimnames(a),dimnames(b))&&
  identical(as.double(a),as.double(b))

native_diag_requested <- function(r) {
  ns<-native_diag_p1(); m<-setNames(rep("",9L),ns);m[1L]<-"polr"
  p<-matrix(0L,9L,9L,dimnames=list(ns,ns));p[1L,-1L]<-1L
  is.list(r)&&identical(r$method,m)&&native_diag_numeric_equal(r$predictorMatrix,p)&&
    identical(r$m,50L)&&identical(r$maxit,20L)&&is.na(r$seed)&&length(r$seed)==1L&&
    isTRUE(r$polr.to.loggedEvents)
}

native_diag_design <- function(pair) {
  d<-pair$input
  native_diag_assert(is.data.frame(d)&&identical(names(d),native_diag_p1()),"P1_INPUT_SCHEMA")
  native_diag_assert(is.ordered(d$horas_cat)&&identical(enc2utf8(levels(d$horas_cat)),
    c("\u226420","21-39","\u226540")),"TARGET_LEVELS")
  native_diag_assert(all(vapply(d[c("sexo","nnivins","p46","grupo1","rama1","area")],is.factor,logical(1))),"FACTOR_LEVELS")
  native_diag_assert(is.logical(pair$A)&&identical(is.na(d$horas_cat),pair$A)&&
    !anyNA(d[-1L]),"MASK_OR_PREDICTOR_MISMATCH")
  full<-model.matrix(~.,d[-1L]);assign<-attr(full,"assign")[-1L]
  x<-full[,-1L,drop=FALSE]
  list(x=x,ry=!pair$A,yobs=d$horas_cat[!pair$A],parent=names(d)[-1L][assign],
    x_hash=native_diag_hash(list(dim=dim(x),names=dimnames(x),values=as.double(x))),
    ry_hash=native_diag_hash(!pair$A),yobs_hash=native_diag_hash(d$horas_cat[!pair$A]))
}

native_diag_begin <- function(pair,requested) {
  native_diag_assert(native_diag_requested(requested),"REQUESTED_SCIENTIFIC_SPECIFICATION_CHANGED")
  native_diag_assert(as.character(utils::packageVersion("mice"))=="3.19.0","MICE_VERSION_CHANGED")
  h<-native_diag_source_hash(get("remove.lindep",asNamespace("mice")))
  native_diag_assert(identical(h,native_diag_source_expected()),"NATIVE_SOURCE_CHANGED")
  reg<-new.env(parent=emptyenv());reg$schema<-"NATIVE_DIAG_V1";reg$source_hash<-h
  reg$expected<-native_diag_design(pair);reg$input_hash<-native_diag_hash(pair$input)
  reg$row_identity<-rownames(pair$input);reg$requested<-requested;reg$calls<-list();reg$errors<-character()
  reg
}
# An exact integer certificate is bounded below 2^53; QR only proposes it.
# Unsupported floating dependencies are rejected, even when QR reports rank loss.

native_diag_certificate <- function(xobs,keep,j) {
  z<-xobs[,j];retained<-xobs[,keep,drop=FALSE]
  if(length(z)>1L&&all(is.finite(z))&&all(z==z[1L]))
    return(list(reason="ZERO_VARIANCE_OBSERVED_FIT_SUBSET",constant=z[1L]))
  for(k in seq_len(ncol(retained))) if(identical(as.double(z),as.double(retained[,k])))
    return(list(reason="EXACT_LINEAR_DEPENDENCE_OBSERVED_FIT_SUBSET",basis=colnames(retained)[k],numerator=1,denominator=1))
  integer_column<-function(v) all(is.finite(v))&&all(v==trunc(v))&&max(abs(v))<2^26
  if(!integer_column(z)) return(NULL)
  good<-vapply(seq_len(ncol(retained)),function(k) integer_column(retained[,k]),logical(1))
  b<-cbind("(Intercept)"=1,retained[,good,drop=FALSE]);q<-qr(b)
  if(q$rank<1L) return(NULL)
  b<-b[,q$pivot[seq_len(q$rank)],drop=FALSE]
  proposal<-tryCatch(qr.coef(qr(b),z),error=function(e) NULL)
  if(is.null(proposal)||any(!is.finite(proposal))) return(NULL)
  for(den in seq_len(1024L)) {
    nums<-round(proposal*den)
    if(any(abs(nums)>=2^26)) next
    terms<-sweep(b,2L,nums,"*");rhs<-z*den
    if(any(!is.finite(terms))||max(rowSums(abs(terms)))>=2^52||max(abs(rhs))>=2^52) next
    if(all(rowSums(terms)==rhs)) return(list(reason="EXACT_LINEAR_DEPENDENCE_OBSERVED_FIT_SUBSET",
      basis=colnames(b),numerator=unname(nums),denominator=as.integer(den)))
  }
  NULL
}

native_diag_observe <- function(x,y,ry,keep,registry) {
  # Trace observation must never replace native data, return values, or RNG.
  record<-tryCatch({
    ex<-registry$expected
    original<-get("remove.lindep",asNamespace("mice"))
    stack<-lapply(seq_len(sys.nframe()),sys.function)
    native_frame<-any(vapply(stack,function(f) inherits(f,"functionWithTrace")&&
      identical(native_diag_source_hash(f),registry$source_hash),logical(1)))
    native_diag_assert(native_frame&&inherits(original,"functionWithTrace")&&
      identical(native_diag_source_hash(original),registry$source_hash),"NOT_NATIVE_EXIT_TRACE")
    matching<-which(vapply(stack,function(f) inherits(f,"functionWithTrace")&&
      identical(native_diag_source_hash(f),registry$source_hash),logical(1)))
    frame<-sys.frames()[[tail(matching,1L)]]
    native_diag_assert(identical(get("eps",frame),1e-4)&&identical(get("maxcor",frame),0.99)&&
      isTRUE(get("allow.na",frame)),"NATIVE_ARGUMENTS_CHANGED")
    native_diag_assert(is.logical(keep)&&length(keep)==ncol(ex$x)&&!anyNA(keep),"NATIVE_KEEP_SCHEMA")
    native_diag_assert(native_diag_numeric_equal(x,ex$x)&&observed_mask_equal(ry,ex$ry,registry$row_identity)&&
      identical(y[ry],ex$yobs),"NATIVE_OBSERVED_INPUT_MISMATCH")
    list(x_hash=ex$x_hash,ry_hash=ex$ry_hash,yobs_hash=ex$yobs_hash,
      keep=unname(keep),native_source_hash=registry$source_hash,native_exit_trace=TRUE)
  },error=function(e) {registry$errors<-c(registry$errors,conditionMessage(e));NULL})
  registry$calls[[length(registry$calls)+1L]]<-if(is.null(record)) list(error=tail(registry$errors,1L)) else record
  invisible(NULL)
}

native_diag_registry_record <- function(registry) list(schema=registry$schema,
  source_hash=registry$source_hash,input_hash=registry$input_hash,requested=registry$requested,
  calls=registry$calls,errors=registry$errors)

native_diag_evaluate <- function(result,pair,evidence) {
  reject<-function(reason) list(status="REVIEW_REQUIRED",diagnostic_status="REVIEW_REQUIRED",
    severity="BLOCKER",native_adaptation=FALSE,native_adaptation_type=character(),
    parent_predictor=character(),design_column=character(),reason=reason,
    loggedEvents_n=if(is.data.frame(result$loggedEvents)) nrow(result$loggedEvents) else 0L,
    iterations_affected=0L,imputations_affected=0L)
  tryCatch({
    ok<-native_diag_assert
    ok(as.character(utils::packageVersion("mice"))=="3.19.0"&&
      identical(native_diag_source_hash(get("remove.lindep",asNamespace("mice"))),native_diag_source_expected()),"INSTALLED_NATIVE_SOURCE_CHANGED")
    ok(is.list(evidence)&&identical(evidence$schema,"NATIVE_DIAG_V1")&&
      identical(evidence$source_hash,native_diag_source_expected())&&
      identical(evidence$input_hash,native_diag_hash(pair$input))&&length(evidence$errors)==0L,"NATIVE_EVIDENCE_BINDING")
    ok(native_diag_requested(result$requested)&&identical(evidence$requested,result$requested),"REQUESTED_CHANGED")
    ok(is.list(result$fit)&&frame_content_equal(result$fit$data,pair$input)&&identical(result$input_hash,pair$input_hash),"FIT_DATA_OR_INPUT_CHANGED")
    fit<-result$fit;ns<-native_diag_p1();ex<-native_diag_design(pair)
    ok(identical(fit$method,result$requested$method)&&native_diag_numeric_equal(fit$predictorMatrix,result$requested$predictorMatrix),"METHOD_OR_PREDICTORMATRIX_CHANGED")
    ok(fit$m==50L&&fit$iteration==20L&&length(result$completions)==50L,"MICE_INCOMPLETE")
    ok(identical(result$effective_method,"POLR")&&result$diagnostics$multinom==0L&&result$diagnostics$mass==1000L,"FALLBACK_OR_FIT_COVERAGE")
    ok(is.null(result$metric_error)&&is.null(result$rng$error)&&length(result$diagnostics$warnings)==0L,"ERROR_OR_INTERNAL_WARNING")
    ok(is.list(fit$imp)&&identical(names(fit$imp),ns)&&is.data.frame(fit$imp$horas_cat)&&
      nrow(fit$imp$horas_cat)==sum(pair$A)&&ncol(fit$imp$horas_cat)==50L&&
      identical(rownames(fit$imp$horas_cat),rownames(pair$input)[pair$A]),"FIT_IMPUTATIONS_INCOMPLETE")
    for(im in seq_len(50L)) {
      d<-result$completions[[im]]
      ok(is.data.frame(d)&&identical(names(d),ns)&&!anyNA(d)&&frame_content_equal(d[-1L],pair$input[-1L]),"COMPLETION_PREDICTOR_CHANGED")
      ok(identical(levels(d$horas_cat),levels(pair$input$horas_cat))&&is.ordered(d$horas_cat)&&
        identical(d$horas_cat[!pair$A],pair$input$horas_cat[!pair$A]),"COMPLETION_LEVEL_OR_OBSERVED_CHANGED")
      ok(identical(as.character(d$horas_cat[pair$A]),as.character(fit$imp$horas_cat[[im]])),"COMPLETION_NOT_STORED_NATIVE_IMPUTATION")
    }
    calls<-evidence$calls;designs<-result$diagnostics$design
    ok(length(calls)==1000L&&length(designs)==1000L,"NATIVE_CALL_COVERAGE")
    certificates<-list();removed_by_call<-character(1000L)
    for(i in seq_len(1000L)) {
      c<-calls[[i]];k<-c$keep
      ok(isTRUE(c$native_exit_trace)&&identical(c$native_source_hash,evidence$source_hash)&&
        identical(c$x_hash,ex$x_hash)&&identical(c$ry_hash,ex$ry_hash)&&identical(c$yobs_hash,ex$yobs_hash)&&
        is.logical(k)&&length(k)==ncol(ex$x)&&!anyNA(k),"NATIVE_CALL_TAMPERED")
      ok(identical(designs[[i]],colnames(ex$x)[k]),"EFFECTIVE_DESIGN_NOT_NATIVE_RETURN")
      removed<-which(!k);removed_by_call[i]<-paste(colnames(ex$x)[removed],collapse=", ")
      for(j in removed) {
        cachekey<-paste(j,paste(which(k),collapse=":"),sep="|")
        if(is.null(certificates[[cachekey]])) {
          cert<-native_diag_certificate(ex$x[ex$ry,,drop=FALSE],k,j)
          ok(!is.null(cert),"REMOVAL_NOT_EXACTLY_IDENTIFIABLE")
          certificates[[cachekey]]<-c(list(design_column=colnames(ex$x)[j],parent_predictor=ex$parent[j]),cert)
        }
      }
    }
    events<-result$loggedEvents;ok(identical(events,fit$loggedEvents),"LOGGEDEVENTS_CHANGED")
    grid<-data.frame(it=rep(seq_len(20L),each=50L),im=rep(seq_len(50L),20L),dep="horas_cat",meth="polr",out=removed_by_call)
    expected_events<-grid[nzchar(grid$out),,drop=FALSE];rownames(expected_events)<-NULL
    if(nrow(expected_events)==0L) ok(is.null(events)||is.data.frame(events)&&nrow(events)==0L,"UNKNOWN_EVENT") else {
      ok(is.data.frame(events)&&identical(names(events),names(grid)),"UNKNOWN_EVENT_SCHEMA")
      ev<-events;rownames(ev)<-NULL
      ok(identical(ev,expected_events),"EVENT_NOT_EXACT_NATIVE_REMOVAL_GRID")
    }
    n<-nrow(expected_events);warnings<-result$rng$warnings
    ok(length(warnings)==0L||n>0L&&length(warnings)==1L&&
      identical(warnings,paste("Number of logged events:",n)),"UNKNOWN_WARNING")
    changed<-any(nzchar(removed_by_call))
    ok(identical(result$predictors_changed,changed),"PREDICTORS_CHANGED_FLAG_INCONSISTENT")
    rows<-if(length(certificates)) do.call(rbind,lapply(certificates,function(z)
      data.frame(parent_predictor=z$parent_predictor,design_column=z$design_column,reason=z$reason,stringsAsFactors=FALSE))) else data.frame(parent_predictor=character(),design_column=character(),reason=character())
    if(nrow(rows)) rows<-unique(rows)
    list(status="VALIDATED",diagnostic_status=if(changed) "NATIVE_IDENTIFIABILITY_ADAPTATION_ACCEPTED" else "NO_NATIVE_ADAPTATION",
      severity=if(changed) "NOTE" else "NONE",native_adaptation=changed,
      native_adaptation_type=if(changed) unique(rows$reason) else character(),
      parent_predictor=rows$parent_predictor,design_column=rows$design_column,reason=rows$reason,
      loggedEvents_n=n,iterations_affected=length(unique(expected_events$it)),
      imputations_affected=length(unique(expected_events$im)),certificates=certificates)
  },error=function(e) reject(conditionMessage(e)))
}

native_diag_finalize <- function(result,pair,registry) {
  evidence<-native_diag_registry_record(registry)
  answer<-native_diag_evaluate(result,pair,evidence)
  list(diagnostic=answer,evidence=evidence)
}

native_diag_validate <- function(result,pair) {
  saved<-result$native_diagnostic
  native_diag_assert(is.list(saved)&&is.list(saved$diagnostic)&&is.list(saved$evidence),"NATIVE_DIAG_MISSING")
  recalculated<-native_diag_evaluate(result,pair,saved$evidence)
  native_diag_assert(identical(recalculated,saved$diagnostic)&&identical(recalculated$status,"VALIDATED"),"NATIVE_DIAG_REVALIDATION_FAILED")
  invisible(recalculated)
}

normalize_source_frame <- function(raw) {
  ck(is.data.frame(raw),"SOURCE_CONTAINER_INVALID")
  normalized<-as.data.frame(raw)
  ck(identical(class(normalized),"data.frame") && identical(names(normalized),names(raw)) &&
    identical(nrow(normalized),nrow(raw)) && identical(row.names(normalized),row.names(raw)) &&
    all(vapply(names(raw),function(n)identical(normalized[[n]],raw[[n]]),logical(1))),"SOURCE_NORMALIZATION_CHANGED_VALUES")
  normalized
}

source_identity_algorithm <- function() "SOURCE_SEMANTIC_UTF8_RAW_XDR2_V1"

source_utf8 <- function(x) {
  ck(is.character(x),"SOURCE_TEXT_TYPE")
  if(length(x)==0L)return(character())
  # Allocate a fresh STRSXP; never relabel an attribute shared with the source.
  z<-character(length(x)); for(i in seq_along(x)) z[i]<-x[[i]]
  mark<-Encoding(z)
  ck(!any(mark=="bytes"),"SOURCE_ENCODING_BYTES_REJECT")
  Encoding(z)[mark=="unknown"]<-"UTF-8"
  ck(all(validUTF8(z[!is.na(z) & Encoding(z)!="latin1"])),"SOURCE_ENCODING_AMBIGUOUS_REJECT")
  enc2utf8(z)
}

source_text_payload <- function(x) {
  ck(is.null(attributes(x)),"SOURCE_METADATA_ATTRIBUTE_UNKNOWN_HARD_STOP")
  z<-source_utf8(x)
  # Length-delimited raw strings distinguish NA, empty, separators and NUL-free text.
  lapply(seq_along(z),function(i) if(is.na(z[i])) list(na=TRUE) else list(na=FALSE,utf8=charToRaw(z[i])))
}

source_atomic_copy <- function(x) {
  ck(typeof(x) %in% c("character","integer","double","logical","raw"),"SOURCE_TYPE_UNSUPPORTED")
  if(is.character(x)) return(source_utf8(x))
  z<-vector(typeof(x),length(x));z[]<-x;attributes(z)<-NULL;z
}

source_attribute_check <- function(x,frame=FALSE) {
  a<-attributes(x);n<-names(a)
  allowed<-if(frame)c("names","row.names","class","origin",".internal.selfref") else c("names","class","levels")
  ck(!anyDuplicated(n) && all(n %in% allowed),"SOURCE_ATTRIBUTE_UNKNOWN_HARD_STOP")
  # Metadata vectors themselves have no recognized attributes. Reject a nested
  # attribute at its first boundary instead of dropping it during UTF-8 copying.
  ck(is.null(attributes(n)) && all(vapply(a,function(v)is.null(attributes(v)),logical(1))),
    "SOURCE_METADATA_ATTRIBUTE_UNKNOWN_HARD_STOP")
  if(".internal.selfref" %in% n) ck(frame && typeof(a[[".internal.selfref"]])=="externalptr","SOURCE_SELFREF_TYPE_REJECT")
  invisible(TRUE)
}

source_atomic_payload <- function(x) {
  source_attribute_check(x)
  attrs<-attributes(x)
  # Attribute order has no semantic role. Names, classes and level order do.
  an<-sort(as.character(names(attrs)),method="radix");av<-lapply(an,function(n) {
    ck(is.character(attrs[[n]]),"SOURCE_ATTRIBUTE_TYPE_REJECT")
    source_text_payload(attrs[[n]])
  })
  z<-source_atomic_copy(x)
  if(is.double(z)) {z[is.nan(z)]<-NaN;z[is.na(z) & !is.nan(z)]<-NA_real_}
  list(type=typeof(x),length=length(x),attributes=list(names=source_text_payload(an),values=av),
    values=if(is.character(z))source_text_payload(z) else z)
}

source_canonical_payload <- function(d) {
  ck(is.data.frame(d) && identical(class(d),"data.frame"),"SOURCE_NORMALIZED_FRAME_REQUIRED")
  source_attribute_check(d,TRUE)
  ck(is.character(names(d)) && !anyNA(names(d)) && !anyDuplicated(names(d)),"SOURCE_COLUMN_ID_INVALID")
  # .internal.selfref is a data.table cache pointer: excluded deliberately, never data.
  an<-sort(setdiff(names(attributes(d)),c("names","row.names",".internal.selfref")),method="radix")
  av<-lapply(an,function(n) {ck(is.character(attr(d,n)),"SOURCE_FRAME_ATTRIBUTE_TYPE_REJECT");source_text_payload(attr(d,n))})
  list(algorithm=source_identity_algorithm(),nrow=nrow(d),ncol=ncol(d),
    column_names=source_text_payload(names(d)),row_identity=source_text_payload(row.names(d)),
    frame_attributes=list(names=source_text_payload(an),values=av),
    columns=unname(lapply(d,source_atomic_payload)))
}

source_canonical_bytes <- function(d) {
  # No original R object, externalptr, ALTREP or native encoding header enters the hash.
  serialize(source_canonical_payload(d),NULL,ascii=FALSE,xdr=TRUE,version=2)
}

source_semantic_hash <- function(d) digest::digest(source_canonical_bytes(d),algo="sha256",serialize=FALSE)

source_detached_copy <- function(d) {
  source_attribute_check(d,TRUE)
  z<-lapply(d,function(x) {
    source_attribute_check(x);v<-source_atomic_copy(x);a<-attributes(x)
    if(!is.null(a)) {a<-lapply(a,source_utf8);names(a)<-source_utf8(names(attributes(x)));attributes(v)<-a};v
  })
  a<-attributes(d);a[[".internal.selfref"]]<-NULL
  a$names<-source_utf8(names(d));a$row.names<-source_atomic_copy(attr(d,"row.names"))
  if(!is.null(a$class))a$class<-source_utf8(a$class)
  if(!is.null(a$origin))a$origin<-source_utf8(a$origin)
  attributes(z)<-a;z
}

execute_with_rng_evidence <- function(pair,method,state,config,executor=impute_candidate) {
  observed<-NULL; count<-0L
  result<-withCallingHandlers(executor(pair,method,state,config),
    candidate_rng_terminal=function(event) {
      ck(identical(event$unit_id,pair$unit_id) && identical(event$method_id,method) &&
        identical(event$start,state),"RNG_EXECUTION_BOUNDARY_MISMATCH")
      count<<-count+1L
      # Captura directa del proceso; no usar un end proporcionado por el executor.
      observed<<-list(schema="RNG_EXECUTION_1",unit_id=pair$unit_id,pair_hash=hobj(pair),
        method_id=method,start=state,end=get(".Random.seed",.GlobalEnv,inherits=FALSE),rng_kind=RNGkind())
    })
  ck(count==1L && !is.null(observed),"RNG_EXECUTION_NOT_OBSERVED_ONCE")
  ck(identical(observed$rng_kind,config$rng) && state_valid(observed$end) &&
    identical(result$rng$start,state) && identical(result$rng$end,observed$end),"RESULT_RNG_TERMINAL_MISMATCH")
  list(result=result,evidence=observed)
}

expected_requested <- function(method,config) {
  check_config(config)
  ck(is.character(method) && length(method)==1L && !is.na(method) &&
    method %in% c("MICE_POLR","MISSFOREST"),"REQUESTED_METHOD_INVALID")
  if(method=="MICE_POLR") {
    meth<-setNames(rep("",length(p1_names())),p1_names());meth[1]<-"polr"
    pred<-matrix(0L,9,9,dimnames=list(p1_names(),p1_names()));pred[1,-1]<-1L
    list(method=meth,predictorMatrix=pred,m=config$m,maxit=config$maxit,
      seed=NA,polr.to.loggedEvents=TRUE)
  } else list(ntree=config$ntree,maxiter=config$maxiter,parallelize=config$parallelize,
    backend=config$backend,num.threads=config$num.threads,R_RANGER_NUM_THREADS="1")
}

validate_requested <- function(requested,method,config) {
  expected<-expected_requested(method,config)
  keys<-names(requested)
  ck(is.list(requested) && !is.object(requested) && !is.null(keys) && !anyNA(keys) &&
    !anyDuplicated(keys) && length(keys)==length(expected) && setequal(keys,names(expected)),
    "REQUESTED_SCHEMA_MISMATCH")
  numeric_fields<-c("m","maxit","ntree","maxiter","num.threads")
  for(field in names(expected)) {
    actual<-requested[[field,exact=TRUE]];target<-expected[[field,exact=TRUE]]
    # Solo equivalencias numericas exactas; no reescribir lo declarado.
    ok<-if(field %in% numeric_fields) {
      is.numeric(actual) && is.null(attributes(actual)) && length(actual)==1L &&
        is.finite(actual) && actual==floor(actual) && actual==target
    } else if(field=="predictorMatrix") {
      is.matrix(actual) && is.numeric(actual) &&
        !predictor_semantics(actual,target)$PREDICTOR_STRUCTURE_CHANGED
    } else identical(actual,target)
    ck(ok,paste0("REQUESTED_CONFIGURATION_MISMATCH:",field))
  }
  invisible(TRUE)
}

validate_result <- function(result,pair,method,ctx,execution_rng=NULL) {
  ck(identical(result$status,"VALIDATED"),"DIAGNOSTICS_REVIEW_REQUIRED")
  ck(identical(result$origin,ctx$origin) && identical(result$method_id,method) && identical(result$unit_id,pair$unit_id) &&
    identical(result$pair_hash,hobj(pair)) && identical(result$input_hash,pair$input_hash),"RESULT_IDENTITY_PAIR")
  validate_requested(result$requested,method,ctx$config)
  component<-if(method=="MICE_POLR") "MICE" else "MISSFOREST"
  ck(identical(result$rng$start,plan_state(ctx$plan,pair$condition_id,pair$replicate_id,component)) && state_valid(result$rng$end),"RESULT_RNG")
  ck(is.list(execution_rng) && identical(execution_rng$schema,"RNG_EXECUTION_1") &&
    identical(execution_rng$unit_id,pair$unit_id) && identical(execution_rng$pair_hash,hobj(pair)) &&
    identical(execution_rng$method_id,method) && identical(execution_rng$start,result$rng$start) &&
    identical(execution_rng$rng_kind,ctx$config$rng) && state_valid(execution_rng$end),"RNG_EXECUTION_EVIDENCE_REQUIRED")
  ck(identical(result$rng$end,execution_rng$end),"RESULT_RNG_TERMINAL_MISMATCH")
  if(method=="MICE_POLR") ck(identical(result$rng$end,result$fit$lastSeedValue),"MICE_RNG_TERMINAL_MISMATCH")
  ck(identical(result$metrics,score_completions(result$completions,pair,method)),"METRICS_RECONSTRUCTION")
  if(method=="MICE_POLR") {
    native_diag_validate(result,pair)
  } else ck(is.null(result$rng$error) && length(result$rng$warnings)==0 && length(result$diagnostics$warnings)==0 &&
    is.null(result$loggedEvents) && !result$predictors_changed,"UNAPPROVED_DIAGNOSTICS")
  if(method=="MICE_POLR") {
    ck(mice_diagnostic_status(result) %in% c("DIAGNOSTIC_AVAILABLE","NATIVE_IDENTIFIABILITY_ADAPTATION_ACCEPTED"),"MICE_DIAGNOSTIC_INCOMPLETE_OR_REVIEW")
    cmp<-predictor_semantics(result$requested$predictorMatrix,result$fit$predictorMatrix)
    ck(!cmp$PREDICTOR_STRUCTURE_CHANGED && result$diagnostics$multinom==0L && result$fit$m==50L &&
      result$fit$iteration==20L && identical(result$fit$method,result$requested$method),"MICE_EFFECTIVE_CONFIGURATION")
    # Reconstruir desde el ajuste para cotejar las métricas calculadas.
    canonical<-unname(lapply(mice::complete(result$fit,"all"),as.data.frame))
    ck(frame_content_equal(result$fit$data,pair$input) && completion_content_equal(result$completions,canonical),
      "MICE_FIT_COMPLETIONS_MISMATCH")
  } else {
    ck(completion_content_equal(result$completions,list(canonical_mf_completion(result$fit))),
      "FOREST_FIT_COMPLETIONS_MISMATCH")
    traces<-result$diagnostics$cpp
    valid_trace<-function(x) is.list(x) && identical(x$num_threads,1L) &&
      is.numeric(x$num_trees) && length(x$num_trees)==1L &&
      !is.na(x$num_trees) && x$num_trees==300 && is.logical(x$prediction) &&
      length(x$prediction)==1L && !is.na(x$prediction)
    ck(is.list(traces) && length(traces)>0L &&
      all(vapply(traces,valid_trace,logical(1))) &&
      any(vapply(traces,function(x) identical(x$prediction,FALSE),logical(1))) &&
      any(vapply(traces,function(x) identical(x$prediction,TRUE),logical(1))) &&
      is.numeric(result$diagnostics$ranger) && length(result$diagnostics$ranger)==1L &&
      is.finite(result$diagnostics$ranger) && result$diagnostics$ranger>0,
      "FOREST_EFFECTIVE_CONFIGURATION")
  }
  invisible(TRUE)
}

mice_diagnostic_status <- function(result) {
  fit<-result$fit
  complete<-inherits(fit,"mids") && identical(as.integer(fit$m),50L) && identical(as.integer(fit$iteration),20L)
  arrays<-list(mean=fit$chainMean,variance=fit$chainVar)
  complete<-complete && all(vapply(arrays,function(a)is.array(a) && length(dim(a))==3L &&
    identical(dim(a)[2:3],c(20L,50L)) && "horas_cat" %in% dimnames(a)[[1]],logical(1)))
  if(complete) complete<-all(vapply(arrays,function(a)all(is.finite(a["horas_cat",,])),logical(1))) && all(fit$chainVar["horas_cat",,]>=0)
  review<-length(result$rng$warnings)>0L || length(result$diagnostics$warnings)>0L || !is.null(fit$loggedEvents)
  accepted<-is.list(result$native_diagnostic) &&
    identical(result$native_diagnostic$diagnostic$diagnostic_status,"NATIVE_IDENTIFIABILITY_ADAPTATION_ACCEPTED") &&
    identical(result$native_diagnostic$diagnostic$status,"VALIDATED")
  if(!complete) "DIAGNOSTIC_INCOMPLETE" else if(accepted) "NATIVE_IDENTIFIABILITY_ADAPTATION_ACCEPTED" else if(review) "REVIEW_REQUIRED" else "DIAGNOSTIC_AVAILABLE"
}
