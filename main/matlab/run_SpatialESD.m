 baseCls=zeros(spot_number,method_number);
 baseCls(:,1)=data1;
 baseCls(:,2)=data2;
 baseCls(:,3)=data3;
 baseCls(:,4)=data4;
 baseCls(:,5)=data5;
 ensemble = SpatialESD( baseCls, method_number);
