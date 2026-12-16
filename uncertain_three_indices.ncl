load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_code.ncl"   
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/gsn_csm.ncl"
load "$NCARG_ROOT/lib/ncarg/nclscripts/csm/shea_util.ncl"

begin

indices = (/"txx", "tnn", "rx5day"/)
in_dir  = "./data/uncertainty/"
out_dir = "./output/uncertainty/"
system("mkdir -p ./output/uncertainty")

do idx = 0, dimsizes(indices)-1
    index_name = indices(idx)
    varname = index_name + "ETCCDI"
    infile = in_dir + index_name + "-all.nc"
    outfile = out_dir + index_name + "-uncertain.nc"

    print("Processing " + index_name)
    if (.not. isfilepresent(infile)) then
        print("ERROR: input file not found: " + infile)
        exit
    end if
    if (isfilepresent(outfile)) then
        print("ERROR: output already exists: " + outfile)
        print("Move or remove the existing output before rerunning.")
        exit
    end if
    f1 = addfile(infile,"r")
    if (.not. isfilevar(f1,varname)) then
        print("ERROR: variable not found: " + varname)
        exit
    end if
    t1 = f1->$varname$      

    shape = dimsizes(t1)
    if (dimsizes(shape).ne.3) then
        print("ERROR: input must be a 3-D array (model, scenario, year)")
        exit
    end if
    if (any(shape.ne.(/18,4,151/))) then
        print("ERROR: expected input dimensions (18, 4, 151)")
        exit
    end if

    year   = ispan(1950, 2100, 1)
    nyr    = dimsizes(year)

    t_base = dim_avg_n_Wrap(t1(:,:,45:64), 2)     ; (18, 4)

    ypoly = new((/18, 4, nyr/), float)
    e     = new((/18, 4, nyr/), float)

    do i = 0, 17
        do j = 0, 3
            nc   = 5
            coef = lspoly_n(year, t1(i,j,:), 1, nc, 0)
            do k = 0, nyr - 1
                ypoly(i,j,k) = coef(0) + coef(1)*year(k) + coef(2)*year(k)^2 \
                             + coef(3)*year(k)^3 + coef(4)*year(k)^4
            end do
            e(i,j,:) = t1(i,j,:) - ypoly(i,j,:)  
        end do
    end do

    ypoly!0 = "ens"
    ypoly!1 = "ssp"
    ypoly!2 = "time"
    e!0 = "ens"
    e!1 = "ssp"
    e!2 = "time"


    x_anom = new((/18, 4, nyr/), float)
    do i = 0, 17
        do j = 0, 3
            x_anom(i,j,:) = ypoly(i,j,:) - t_base(i,j)
        end do
    end do
    x_anom!0 = "ens"
    x_anom!1 = "ssp"
    x_anom!2 = "time"


    v_std = dim_variance_n_Wrap(e, (/1,2/))  
    v     = dim_avg_n_Wrap(v_std, 0)         
    v!0   = "value"

    m_std = dim_variance_n_Wrap(x_anom, 0)   
    m     = dim_avg_n_Wrap(m_std, 0)          
    m!0   = "time"

    m_avg = dim_avg_n_Wrap(x_anom, 0)        
    s     = dim_variance_n_Wrap(m_avg, 0)   
    s!0   = "time"

    total   = v + s + m                    
    total!0 = "time"

    g = dim_avg_n_Wrap(x_anom, (/0,1/))  

    fi = (1.65 * sqrt(v))     / abs(g)
    fi!0 = "time"
    fm = (1.65 * sqrt(m))     / abs(g)
    fm!0 = "time"
    fs = (1.65 * sqrt(s))     / abs(g)
    fs!0 = "time"
    ft = (1.65 * sqrt(total)) / abs(g)
    ft!0 = "time"

    I_variance   = v / total
    I_variance!0 = "time"
    M_variance   = m / total
    M_variance!0 = "time"
    S_variance   = s / total
    S_variance!0 = "time"

    ncdf1 = addfile(outfile,"c")
    ncdf1->i_uncertain = fi
    ncdf1->m_uncertain = fm
    ncdf1->s_uncertain = fs
    ncdf1->t_uncertain = ft
    ncdf1->I_variance  = I_variance
    ncdf1->M_variance  = M_variance
    ncdf1->S_variance  = S_variance
    print(ncdf1)

    delete(ncdf1)
    delete(f1)
    delete(t1)
    delete(t_base)
    delete(coef)
    print("Finished: " + outfile)
end do

end
