load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"   
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"

begin
tcvf=1.64485
tcvf66=0.954165
; print(tcvf)
; print(tcvf66)

f1 = systemfunc("ls ./data/etccdi/ssp585/txx/*.nc")
; print(f1)
f2 = systemfunc("ls ./data/etccdi/ssp585/tnn/*.nc")
f3 = systemfunc("ls ./data/etccdi/ssp585/rx5day/*.nc")

fg1 = addfile("./data/gmst/model/tas-gmst-ssp585.nc","r")
r_trend=fg1->trend
r_trend=r_trend*10.0
; printVarSummary(r_trend)
r_trend_avg=dim_avg_n(r_trend,0)
; print(r_trend_avg)
r_trend_std=stddev(r_trend)

r_trend_all=new((/21/),float)
r_trend_all(0)=r_trend_avg
r_trend_all(1:20)=r_trend
; print(r_trend_all)
fg_std=addfile("./data/iv/iv-all.nc", "r")
internal=fg_std->std
internal=internal*10.0
internal_avg=avg(internal)
print(internal_avg)

e1=addfile("./data/gmst/observations/all/ERA5.nc","r")
te1=e1->t2m(252:659,:,:)
te1=te1-273.15
te1!0 = "time"
te1!1 = "lat"
te1!2 = "lon"

e2=addfile("./data/gmst/observations/all/NCEP.nc","r")
te2=e2->air(396:803,:,:)
te2=te2-273.15
te2!0 = "time"
te2!1 = "lat"
te2!2 = "lon"
; printVarSummary(te2)

e3=addfile("./data/gmst/observations/all/JRA55.nc","r")
te3=e3->GSMT(252:659,:,:)
te3=te3-273.15
te3!0 = "time"
te3!1 = "lat"
te3!2 = "lon"
; printVarSummary(te3)

;
te=new((/3, 408, 180,360/), float)
te(0,:,:,:)=te1
te(1,:,:,:)=te2
te(2,:,:,:)=te3
; te(3,:,:,:)=te4
te!0 = "ens"
; printVarSummary(te)

rad=4.*atan(1.)/180.
clat= te&lat           
weight=cos(rad*clat)

te_obs=new((/3, 1/), float)
do k = 0, dimsizes(te(:,0,0,0))-1
    t_mean=wgt_areaave(te(k,:,:,:), weight, 1.0, 1)
    t_mean!0="time"
    tmp_annual_mean=month_to_annual(t_mean, 1)
    te_trend=trend_manken(tmp_annual_mean, False, 0)
    te_obs(k,:)=te_trend(1)*10.0
end do
; print(te_obs)

e5=addfile("./data/gmst/observations/HadCRUT-1850-2021.nc","r")
te5=e5->GMST(131:164)
te5_trend=trend_manken(te5, False, 0)
te5_trend1=te5_trend(1)*10.0*1.074
; print(te5_trend1)
e6=addfile("./data/gmst/observations/GISTEMP-1950-2021.nc","r")
te6=e6->GMST(31:64)
te6_trend=trend_manken(te6, False, 0)
te6_trend1=(te6_trend(1)+0.014/10.0)*10.0
; print(te6_trend1)

te_obs_all=new((/5, 1/), float)
te_obs_all(0:2,:)=te_obs
te_obs_all(3,:)=te5_trend1
te_obs_all(4,:)=te6_trend1

obs_avg=dim_avg_n(te_obs_all, 0)
obs_avg!0="ens"
print(obs_avg)

; ncdf1=addfile("./output/obs/obs_avg.nc","c")
; ncdf1->trend=obs_avg
; print(ncdf1)

obs_std=stddev(te_obs_all)
print(obs_std)

obs_1o=obs_avg-internal_avg
obs_2o=obs_avg+internal_avg
obs_3o=obs_avg-(internal_avg*2)
obs_4o=obs_avg+(internal_avg*2)

n=dimsizes(f1)
r_project_hot=new((/3,n/),float)

do i = 0, n-1
    fb1=addfile(f1(i), "r")
    t21=fb1->txxETCCDI(65:150,0,0)
    t21_base=fb1->txxETCCDI(45:64,0,0)
    t21=t21-dim_avg_n_Wrap(t21_base,0)
    r_project_hot(0,i)=avg(t21)

    fb2=addfile(f2(i), "r")
    t22=fb2->tnnETCCDI(65:150,0,0)
    t22_base=fb2->tnnETCCDI(45:64,0,0)
    t22=t22-dim_avg_n_Wrap(t22_base,0)
    r_project_hot(1,i)=avg(t22)

    fb3=addfile(f3(i), "r")
    t23=fb3->rx5dayETCCDI(65:150,0,0)
    t23_base=fb3->rx5dayETCCDI(45:64,0,0)
    t23=t23-dim_avg_n_Wrap(t23_base,0)
    r_project_hot(2,i)=avg(t23)
end do

; printMinMax(r_project_txx(3,:), False)
; printMinMax(r_project_tnn(3,:), False)
; printMinMax(r_project_rx5day(3,:), False)

r_project_hot_avg=dim_avg_n(r_project_hot,1)
r_project_hot_std=dim_stddev_n(r_project_hot, 1)

raw_all=new((/3,5/),float)
do i=0,2
    raw_all(i,0)=r_project_hot_avg(i)+r_project_hot_std(i)*(-tcvf)
    raw_all(i,1)=r_project_hot_avg(i)+r_project_hot_std(i)*(-tcvf66)
    raw_all(i,2)=r_project_hot_avg(i)
    raw_all(i,3)=r_project_hot_avg(i)+r_project_hot_std(i)*(tcvf66)
    raw_all(i,4)=r_project_hot_avg(i)+r_project_hot_std(i)*(tcvf)
end do
print(raw_all)

; ncdf2=addfile("./output/raw/ssp585/hot-ssp585.nc","c")
; ncdf2->EC=raw_all
; print(ncdf2)

r_txx_all=new((/n+1/),float)
r_txx_all(0)=r_project_hot_avg(0)
r_txx_all(1:n)=r_project_hot(0,:)
printVarSummary(r_txx_all)
r_tnn_all=new((/n+1/),float)
r_tnn_all(0)=r_project_hot_avg(1)
r_tnn_all(1:n)=r_project_hot(1,:)

r_rx5day_all=new((/n+1/),float)
r_rx5day_all(0)=r_project_hot_avg(2)
r_rx5day_all(1:n)=r_project_hot(2,:)

mask_all=new((/3,n+1/),float)
mask_all(0,:)=r_txx_all
mask_all(1,:)=r_tnn_all
mask_all(2,:)=r_rx5day_all


coef1_hot=escorc(r_trend, r_project_hot(0,:))
coef2_hot=escorc(r_trend, r_project_hot(1,:))
coef3_hot=escorc(r_trend, r_project_hot(2,:))

coef_all=new((/3,1/),float)
coef_all(0,:)=coef1_hot
coef_all(1,:)=coef2_hot
coef_all(2,:)=coef3_hot

prob1=rtest(coef1_hot, dimsizes(r_trend), 0)
prob2=rtest(coef2_hot, dimsizes(r_trend), 0)
prob3=rtest(coef3_hot, dimsizes(r_trend), 0)

prob=new((/3,1/),float)
prob(0,:)=prob1
prob(1,:)=prob2
prob(2,:)=prob3
print(prob)

yline_original=new((/3,51/),float)
; yline_95=new((/3,n+1/),float)
; yline_5=new((/3,n+1/),float)
do i=0,2
    re1_hot=regline_stats(r_trend_all, mask_all(i,:))
    xline=ispan(0,50,1)/10.0
    r_b=re1_hot@b 
    yline_original(i,:)=r_b(0)+re1_hot*xline   
end do

; re1_hot=regline_stats(r_trend_all, mask_all(i,:))
; y5=re1_hot@YPI025 
; print(y5)
; y95=re1_hot@YPI975
; q=dim_pqsort(r_trend_all, 2)
; yline_5=y5(q)
; yline_95=y95(q)

EC_mean=new((/3/),float)
EC_std=new((/3/),float)
k_EC=new((/3/),float)
std_EC=new((/3/),float)
EC_all=new((/3,5/),float)
EC=new((/3/),float)
RRV=new((/3/),float)

do i=0,2
    EC_mean(i)=r_project_hot_avg(i)+coef_all(i,:)*r_project_hot_std(i)*r_trend_std*(obs_avg-r_trend_avg)/(r_trend_std^2+internal_avg^2)
    EC_std(i)=r_project_hot_std(i)*sqrt(1-coef_all(i,:)^2/(1+internal_avg^2/r_trend_std^2))
    std_EC(i)=sqrt(1-coef_all(i,:)^2/(1+internal_avg^2/r_trend_std^2))
    k_EC(i)=coef_all(i,:)*r_project_hot_std(i)*r_trend_std/(r_trend_std^2+internal_avg^2)
    EC_all(i,0)=EC_mean(i)+EC_std(i)*(-tcvf)
    EC_all(i,1)=EC_mean(i)+EC_std(i)*(-tcvf66)
    EC_all(i,2)=EC_mean(i)
    EC_all(i,3)=EC_mean(i)+EC_std(i)*(tcvf66)
    EC_all(i,4)=EC_mean(i)+EC_std(i)*(tcvf)
    RRV(i)=(1-EC_std(i)^2/r_project_hot_std(i)^2)*100
end do
; line 
yline_EC=new((/3,51/),float)
do i=0,2
    b_EC=r_project_hot_avg(i)-k_EC(i)*r_trend_avg 
    yline_EC(i,:)=b_EC+k_EC(i)*xline
end do
EC_all!0="index"
EC_all!1="value"
print(EC_all)


trend_dif=obs_avg-r_trend
trend_dif!0="ens"
k_EC!0="index"
printVarSummary(k_EC)

end